function M = cadence_beat_motion(d, cams, varargin)
%CADENCE_BEAT_MOTION  How far the tissue moves with each paced beat, in pixels.
%
%   M = cadence_beat_motion(d)            % d = raw / converted cmos_all_data
%   M = cadence_beat_motion(d, cams)
%   M = cadence_beat_motion(d, cams, 'MaxFrames', 60, 'MaxBeats', 30)
%
%   For each camera the RAW frames are averaged over the paced beats (stimulus
%   onsets in analog1), and the averaged beat is tracked with the same tracker
%   as motion correction (trackCardiacMotion), against the frames just before
%   the stimulus. The displacement is smoothed (Gaussian, 5 px, inside the SNR
%   mask) and its median over the tissue is followed through the beat.
%
%   M  struct array, one per camera:
%     .cam       camera number
%     .peak_px   largest displacement in the beat (3-point moving average)
%     .rest_px   displacement in the frames before the stimulus (tracking noise)
%     .ratio     peak_px / rest_px
%     .n_beats   beats averaged
%     .note      why the values are NaN, '' otherwise
%
%   This is a MEASUREMENT, not a decision: nothing is corrected here. Motion
%   that is not locked to the beat (breathing, a bumped preparation) averages
%   out and is not reported. Recordings without a stimulus or with fewer than 3
%   whole beats return NaN.
    if nargin < 2 || isempty(cams), cams = 1:double(d.num_files); end
    p = inputParser;
    p.addParameter('MaxFrames', 60);
    p.addParameter('MaxBeats', 30);
    p.parse(varargin{:});
    o = p.Results;

    M = struct('cam', {}, 'peak_px', {}, 'rest_px', {}, 'ratio', {}, 'n_beats', {}, 'note', {});
    locs = [];
    if isfield(d, 'analog1') && ~isempty(d.analog1), [~, locs] = findpeaks(double(d.analog1(:))); end
    for c = cams(:)'
        f = sprintf('CAM%d', c);
        r = struct('cam', c, 'peak_px', NaN, 'rest_px', NaN, 'ratio', NaN, 'n_beats', 0, 'note', '');
        T = size(d.(f), 3);
        if numel(locs) < 3
            r.note = 'no stimulus';  M(end+1) = r; %#ok<AGROW>
            continue;
        end
        period = round(median(diff(locs)));
        pre  = min(10, max(3, round(period / 5)));
        post = period - pre - 1;
        on   = locs(locs - pre >= 1 & locs + post <= T);
        if numel(on) < 3
            r.note = 'fewer than 3 whole beats';  M(end+1) = r; %#ok<AGROW>
            continue;
        end
        on = on(unique(round(linspace(1, numel(on), min(numel(on), o.MaxBeats)))));
        k  = [-pre:-1, unique(round(linspace(0, post, min(post + 1, o.MaxFrames - pre))))];
        A  = zeros([size(d.(f), 1), size(d.(f), 2), numel(k)]);
        for b = on(:)', A = A + double(d.(f)(:, :, b + k)); end
        A  = A / numel(on) + motion_background(d, f);

        rest = mean(A(:, :, 1:pre), 3);
        [~, D] = trackCardiacMotion(cat(3, rest, A), 'RefFrame', 1, 'ReturnDisp', true, 'Verbose', false);
        D = double(D(:, :, :, 2:end));

        snr = [f '_SNR'];
        if isfield(d, snr), mk = logical(create_snr_mask(d.(snr), 3, true));
        else,               mk = logical(create_snr_mask(extract_snr_mask(d.(f)), 3, true)); end
        in = imerode(mk, strel('disk', 4));
        if ~any(in(:))
            r.note = 'no tissue above SNR 3';  M(end+1) = r; %#ok<AGROW>
            continue;
        end
        w = max(imgaussfilt(double(mk), 5), 1e-6);
        s = nan(1, numel(k));
        for q = 1:numel(k)
            m = hypot(imgaussfilt(D(:, :, 1, q) .* mk, 5) ./ w, imgaussfilt(D(:, :, 2, q) .* mk, 5) ./ w);
            s(q) = median(m(in));
        end
        r.rest_px = median(s(1:pre));
        sm = movmean(s, 3);
        r.peak_px = max(sm(pre+1:end));
        r.ratio   = r.peak_px / max(r.rest_px, 1e-3);
        r.n_beats = numel(on);
        M(end+1) = r; %#ok<AGROW>
    end
end
