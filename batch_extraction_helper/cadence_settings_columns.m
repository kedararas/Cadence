function row = cadence_settings_columns(row, d)
%CADENCE_SETTINGS_COLUMNS  Medians-table columns that say how a recording was processed.
%   row = cadence_settings_columns(row, d)   % d = cmos_all_data with metrics
%   Used by cadence_batch_extract and cadence_recompute_medians.
%
% Motion           was motion correction applied: "not corrected", "corrected",
%                  "requested, not applied" (no beat found); "" = not recorded
%                  (conditioned by the app, or before v1.0.4's final build)
% Motion_px/_ratio beat-linked motion of the raw frames in the camera that moves
%                  most: peak displacement (px), and peak / rest. Judge by the
%                  pixels: on the seven test recordings (2026-12-23) still ones
%                  (slice, wedge, VT) were <= 0.06 px and moving whole hearts
%                  0.18-0.48 px, while the ratio overlapped (a still wedge
%                  reached 6x because its resting noise is so low).
% Motion_cams      the same for every camera
% Duration_window  "fixed" or "periodic" (PeriodicWindow)
    row.Motion = "";  row.Motion_px = NaN;  row.Motion_ratio = NaN;  row.Motion_cams = "";  row.Duration_window = "";
    if isfield(d, 'duration_window'), row.Duration_window = string(d.duration_window); end
    if isfield(d, 'motion_correction') && isstruct(d.motion_correction)
        q = d.motion_correction;
        if ~q.requested, row.Motion = "not corrected"; elseif q.applied, row.Motion = "corrected"; else, row.Motion = "requested, not applied"; end
    end
    if ~isfield(d, 'beat_motion') || ~isstruct(d.beat_motion) || isempty(d.beat_motion), return; end
    b = d.beat_motion;
    [mx, k] = max([b.peak_px]);
    if isfinite(mx), row.Motion_px = mx;  row.Motion_ratio = b(k).ratio; end
    t = strings(1, numel(b));
    for k = 1:numel(b)
        if isfinite(b(k).ratio), t(k) = sprintf('CAM%d %.2f px (%.1fx rest)', b(k).cam, b(k).peak_px, b(k).ratio);
        else,                    t(k) = sprintf('CAM%d not measured (%s)', b(k).cam, b(k).note); end
    end
    row.Motion_cams = strjoin(t, '; ');
end
