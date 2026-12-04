function data = cadence_extract_apd(d, P, camera, rep_val, label)
%CADENCE_EXTRACT_APD  Per-pixel duration / repolarization at one level (port of the app's extract_apd).
%
%   data = cadence_extract_apd(d, P, camera, rep_val, label)
%
%   d        cmos_all_data (needs CAM<camera>_average and CAM<camera>_image)
%   P        struct with fields acqFreq, row, col, combo_masks (cell per camera), Log
%   camera   camera index
%   rep_val  fraction of amplitude REMAINING at the level (APD80 -> 0.2)
%   label    text for log lines
%
%   Returns the app's 9-slot cell: {1} masked duration map (ms), {2} background
%   image, {3} pixel trace, {4} fitted trace, {5} camera label, {6} unmasked
%   duration, {7} masked repolarization time (ms), {8} pixel repolarization,
%   {9} unmasked repolarization.  Ensemble-average path only.
% Port of Cadence_Feature_Extraction/extract_apd (ensemble path).
    row = P.row; col = P.col;
    win_data = analysis_window(d, camera);

    [~, ~, T] = size(win_data);
    win_norm  = normalize_data(win_data, [0 100]);

    % Shared engine (feature_extraction_helper/window_duration.m). With
    % P.PeriodicWindow true the ensemble window is read as one period of a
    % periodic beat for pixels the fixed window censors (crossing after the
    % window end); see window_duration. Both options default to false (opt-in):
    % false reproduces the published fixed-window engine (v1.0.3, the apps).
    % P.FillBaseline is experimental (see window_duration).
    wo = struct('periodic',  isfield(P, 'PeriodicWindow') && ~isempty(P.PeriodicWindow) && P.PeriodicWindow, ...
                'fill_base', isfield(P, 'FillBaseline') && ~isempty(P.FillBaseline) && P.FillBaseline, ...
                'mask',      P.combo_masks{camera,1});
    [apd, rep, act_times, wi] = window_duration(win_data, rep_val, P.acqFreq, wo);
    base = wi.base;  amp = wi.amp;

    % incomplete-recovery check (ensemble window)
    tail_n   = max(3, round(0.1 * T));
    tail_lvl = median(win_norm(:,:,end-tail_n+1:end), 3);
    base_err = (base - tail_lvl) ./ amp;
    base_err(isnan(act_times)) = NaN;
    med_err  = median(abs(base_err(:)), 'omitnan');
    if med_err > 0.05
        P.Log(sprintf(['WARNING CAM%d %s: pre-activation baseline differs from end-window diastole ' ...
            'by %.1f%% of amplitude (median); APD may be biased short.'], camera, label, 100 * med_err));
    end
    if ~isempty(wi.period) && wi.recovered_late + wi.recovered_base + wi.rejected_base > 0
        P.Log(sprintf(['CAM%d %s: periodic beat (period %d frames) measured %d pixels whose crossing ' ...
            'falls after the window end and %d with no pre-activation baseline in the window ' ...
            '(%d no-baseline pixels left censored: activation not continuous with the tissue).'], ...
            camera, label, wi.period, wi.recovered_late, wi.recovered_base, wi.rejected_base));
    elseif wo.periodic && ~isempty(wi.skipped)
        P.Log(sprintf('CAM%d %s: periodic beat not used (%s).', camera, label, wi.skipped));
    end

    oap        = squeeze(win_norm(row, col, :));
    act_loc    = round(act_times(row, col));
    rep_loc    = min(round(rep(row, col)), T);   % a periodic-beat crossing can fall after T
    fitted_oap = nan(T, 1);
    if ~isnan(act_loc) && ~isnan(rep_loc)
        fitted_oap(act_loc:rep_loc) = oap(act_loc:rep_loc);
    end

    rep = rep * (1000 / P.acqFreq);
    apd = apd * (1000 / P.acqFreq);

    data = cell(1, 9);
    data{1,1} = apd;  data{1,7} = rep;
    if ~isempty(P.combo_masks{camera,1})
        m = ~isnan(act_times .* P.combo_masks{camera,1});
        data{1,1}(~m) = NaN;
        data{1,7}(~m) = NaN;
    end
    data{1,2} = get_bg_image(d, camera);
    data{1,3} = oap;
    data{1,4} = fitted_oap;
    data{1,5} = num2str(camera);
    data{1,6} = apd;
    data{1,8} = rep(row, col);
    data{1,9} = rep;

    elig = ~isnan(act_times);
    if ~isempty(P.combo_masks{camera,1})
        elig = elig & ~isnan(P.combo_masks{camera,1});
    end
    n_all = nnz(elig);
    n_bad = nnz(elig & isnan(data{1,1}));
    P.Log(sprintf('CAM%d %s: %d of %d activated pixels (%.1f%%) censored (no crossing or duration<=0).', ...
        camera, label, n_bad, n_all, 100 * n_bad / max(n_all, 1)));
end




function win = analysis_window(d, cam)
    f = sprintf('CAM%d_average', cam);
    if ~isfield(d, f) || isempty(d.(f))
        error('cadence_extract_apd:noAverage', 'CAM%d has no ensemble average (CAM%d_average).', cam, cam);
    end
    win = d.(f);
end

function bg = get_bg_image(d, cam)
    bg = d.(sprintf('CAM%d_image', cam));
end
