function [dur, rep, act, info] = window_duration(win_data, rep_val, fs, opts)
%WINDOW_DURATION  Per-pixel duration (APD / CaTD) and repolarization time at one level.
%
%   [dur, rep, act, info] = window_duration(win_data, rep_val, fs, opts)
%
%   win_data  [rows x cols x T] analysis window: the ensemble average
%             (CAMn_average) or a user-selected window of the full stack
%   rep_val   fraction of amplitude REMAINING at the level (APD80 -> 0.2)
%   fs        acquisition rate (Hz)
%   opts      struct, all optional:
%     .periodic   true for the ensemble average (see "Periodic beat" below);
%                 false (default) for a user-selected window
%     .fill_base  (periodic only) also give a baseline to pixels activated in
%                 the window's first frames, under the latency rule below.
%                 Default false: the latency rule is NOT reliable (2026-12-03:
%                 it rejects genuine early tissue when the window is aligned by
%                 auto-detected onset, and genuine tissue at 45-50 ms CL; it
%                 only happened to reject the out-of-phase rim of Fig 4).
%     .mask       tissue mask (logical, or NaN = background as in
%                 combo_masks); used for the population checks. Default: all
%                 pixels with a valid activation.
%
%   dur, rep  duration and repolarization time, in FRAMES (sub-frame), NaN
%             where censored. rep is on the window's frame axis and may exceed
%             T for a pixel recovered by the periodic search.
%   act       sub-frame 50% activation (compute_lat_50), frames
%   info      struct: n_no_base, n_late (censored by the fixed window, by
%             cause), recovered_base, recovered_late, rejected_base (no-
%             baseline pixels left censored by the latency rule), period
%             (frames; [] if the periodic reading was not used), skipped
%             (reason text, '' if used), base and amp (fixed-window baseline
%             and amplitude maps, normalized 0-100 units)
%
%   Algorithm (unchanged from the app's extract_apd, 2026-09):
%     baseline  median of the pixel's pre-activation frames in the window,
%               censored if fewer than max(3, 5 ms) frames
%     amplitude peak after activation minus baseline
%     level     baseline + rep_val * amplitude
%     crossing  first frame after the peak at or below the level, linearly
%               interpolated
%
%   Periodic beat (added 2026-12-03, R2.12). ensembleAverageFull cuts each beat
%   from 10% of the cycle before the stimulus to one cycle after it, so the
%   averaged window is one period N plus a 10% overlap (T = N + round(0.1 N)).
%   Two kinds of pixel fail in that fixed window at fast pacing although the
%   beat itself is fine:
%     - activated late: the crossing falls after the window ends;
%     - activated within 5 ms of the window start (i.e. in the last 10% of the
%       cycle before the stimulus): too few pre-activation frames for a
%       baseline.
%   For those pixels only, the window is read as one period of a periodic
%   beat (frame k and k + N are the same phase):
%     - the crossing search continues past the window end, up to the pixel's
%       NEXT activation (activation + N). A pixel that does not fall to the
%       level before it next activates stays censored: that is genuine
%       incomplete repolarization;
%     - a no-baseline pixel gets the median of the round(0.1 N) frames (at
%       least the 5 ms minimum) before its activation, read backwards across
%       the period boundary. It is accepted only if its activation, counted as
%       a LATE activation of the previous beat (latency after the stimulus =
%       act - pre - 1 + N), is continuous with the tissue's own activation:
%       latency <= 99th percentile of the latencies of tissue pixels activated
%       after the stimulus + 0.1 N. At 40-50 ms CL in the rat the activation
%       spread fills most of the cycle and these pixels are real late tissue;
%       at 85 ms (Fig 4) the pixels that fail this rule sit on the tissue edge
%       with non-AP shapes and are left censored.
%   The periodic reading is used only when the tissue-mean beat has exactly
%   one upstroke per period (one upward crossing of its 50% level, read
%   circularly): a window holding several beats (loss of 1:1 capture) is not
%   one period of a periodic beat.
%   Every pixel the fixed window already measures keeps exactly the value it
%   had before; the periodic reading only fills pixels that were censored.

    if nargin < 4 || isempty(opts), opts = struct(); end
    if islogical(opts) || isnumeric(opts), opts = struct('periodic', logical(opts)); end
    periodic  = isfield(opts, 'periodic')  && opts.periodic;
    fill_base = isfield(opts, 'fill_base') && opts.fill_base;
    mask      = [];  if isfield(opts, 'mask'), mask = opts.mask; end

    [R, C, T] = size(win_data);
    win_norm  = normalize_data(win_data, [0 100]);
    t_idx     = reshape(1:T, 1, 1, T);

    act  = compute_lat_50(win_data);
    act3 = reshape(act, R, C, 1);

    pre_act                = win_norm;
    pre_act(t_idx >= act3) = NaN;
    base                   = median(pre_act, 3, 'omitnan');
    n_pre   = sum(~isnan(pre_act), 3);
    min_pre = max(3, round(0.005 * fs));
    no_base = n_pre < min_pre;
    base(no_base) = NaN;

    post_act               = win_norm;
    post_act(t_idx < act3) = NaN;
    [pk_val, pk]           = max(post_act, [], 3);
    amp                    = pk_val - base;
    thr                    = base + rep_val .* amp;

    [hit, rep_frame] = max(cumsum((win_norm <= thr) & (t_idx > pk), 3) == 1, [], 3);
    rep  = double(rep_frame);
    [rr, cc] = ndgrid(1:R, 1:C);
    prevf    = max(rep_frame - 1, 1);
    v_hi     = win_norm(sub2ind([R C T], rr, cc, rep_frame));
    v_lo     = win_norm(sub2ind([R C T], rr, cc, prevf));
    den      = v_lo - v_hi;
    ok       = hit & (rep_frame > 1) & (den > 0);
    frac     = zeros(R, C);
    frac(ok) = (v_lo(ok) - thr(ok)) ./ den(ok);
    rep(ok)  = (rep_frame(ok) - 1) + frac(ok);
    rep(~hit | ~(amp > 0) | isnan(base)) = NaN;

    dur = rep - act;
    bad = dur <= 0 | isnan(dur);
    dur(bad) = NaN;  rep(bad) = NaN;

    info = struct('n_no_base', nnz(isfinite(act) & no_base), ...
                  'n_late', nnz(isfinite(act) & ~no_base & ~hit & amp > 0), ...
                  'recovered_base', 0, 'recovered_late', 0, 'rejected_base', 0, ...
                  'period', [], 'skipped', '', 'base', base, 'amp', amp);
    if ~periodic, info.skipped = 'not periodic'; return; end
    N = ensemble_period(T);
    if isempty(N), info.skipped = 'window length is not N + round(0.1 N)'; return; end
    pre = T - N;

    tissue = isfinite(act);
    if ~isempty(mask)
        if islogical(mask), tissue = tissue & mask; else, tissue = tissue & ~isnan(mask) & mask ~= 0; end
    end
    if ~any(tissue(:)), info.skipped = 'no tissue'; return; end

    % ---- guard: one upstroke per period in the tissue-mean beat ----
    M   = reshape(win_norm, R * C, T);
    pop = mean(M(tissue(:), 1:N), 1, 'omitnan');
    pop = (pop - min(pop)) / (max(pop) - min(pop) + eps);
    up  = nnz(pop < 0.5 & circshift(pop, -1) >= 0.5);
    if up ~= 1
        info.skipped = sprintf('tissue-mean beat has %d upstrokes per period', up);
        return;
    end
    info.period = N;

    % ---- latency limit for no-baseline pixels ----
    lat_post = act(tissue & act > pre + 1) - pre - 1;          % frames after the stimulus
    if isempty(lat_post), lat_max = -Inf;
    else, lat_max = prctile(lat_post, 99) + round(0.1 * N); end

    % ---- periodic reading, censored pixels only ----
    L   = max(min_pre, round(0.1 * N));         % baseline span before activation
    idx = find(isfinite(act) & isnan(dur) & isfinite(pk_val));
    ph  = @(k) mod(k - 1, N) + 1;               % window frame -> frame of the first period
    for ii = 1:numel(idx)
        p = idx(ii);  v = M(p, :);  a = act(p);
        if no_base(p)
            if ~fill_base || (a - pre - 1 + N) > lat_max
                info.rejected_base = info.rejected_base + tissue(p);
                continue;
            end
            k  = ceil(a) - (1:L);               % frames strictly before activation
            b  = median(v(ph(k)), 'omitnan');
        else
            b  = base(p);
        end
        A = pk_val(p) - b;
        if ~(A > 0), continue; end
        th = b + rep_val * A;
        kn = floor(a + N);                      % last frame before the next activation
        e  = [v, v(ph(T + 1:kn))];              % the window, then the next period
        k  = find(e(pk(p) + 1:end) <= th, 1) + pk(p);
        if isempty(k) || k > kn || k < 2, continue; end
        d  = e(k - 1) - e(k);
        r  = k;  if d > 0, r = (k - 1) + (e(k - 1) - th) / d; end
        if r - a <= 0 || r - a >= N, continue; end
        rep(p) = r;  dur(p) = r - a;
        if no_base(p), info.recovered_base = info.recovered_base + 1;
        else,          info.recovered_late = info.recovered_late + 1; end
    end
end

function N = ensemble_period(T)
% Period of an ensembleAverageFull window: T = N + round(0.1 * N).
    N = [];
    for n = max(1, floor(T / 1.1) - 2):ceil(T / 1.1) + 2
        if n + round(0.1 * n) == T, N = n; return; end
    end
end
