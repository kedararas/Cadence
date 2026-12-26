function [x, info] = remove_row_noise(x, varargin)
%REMOVE_ROW_NOISE  Remove camera row (line) noise from an optical-mapping stack.
%
%   x = remove_row_noise(x)
%   [x, info] = remove_row_noise(x, Name, Value, ...)
%
%   CMOS cameras add a small offset that is common to every pixel of a sensor
%   row and changes from frame to frame (row read-out noise). It is spatially
%   coherent, so SVD keeps it: at rank 15 it appears as horizontal stripes in
%   the conditioned frames and in maps made from few beats (rank 8 discarded
%   most of it on voltage cameras but not on calcium cameras). Ensemble
%   averaging over many beats attenuates it, since it is not locked to the
%   stimulus. Measured on rat whole-heart recordings (MiCAM05, 256 x 256) it
%   is ~1 count rms, 3-12% of the tissue signal amplitude.
%
%   The pixels outside the heart see that offset plus their own noise, so per
%   frame and row the offset is estimated as the MEDIAN over the row's
%   background pixels of (pixel value - pixel temporal median).
%
%   Background pixels also see fluorescence SCATTERED from the heart: an
%   AP/CaT-shaped signal, locked to the beat, 9-18% of the tissue signal
%   within 10 px of the heart falling to ~3% at 60 px (Fig 4 rat, 2026-12).
%   It varies smoothly from row to row, whereas the camera offset is
%   independent from row to row. Only the row-to-row part of the estimate is
%   therefore removed: per frame, the estimate minus its Gaussian smooth across
%   rows ('RowSigma'). Subtracting the raw estimate instead takes a few % of
%   tissue signal out of each row and shortened Ca durations by ~2 ms.
%
%   INPUTS
%     x      [rows x cols x frames] stack (any stage; denoise_svd applies it
%            to its reconstruction)
%
%   Name/Value
%     'Background'     [rows x cols] logical: pixels with no tissue signal.
%                      Default: detected from the data (see METHOD).
%     'MinBackground'  background pixels a row needs to be corrected
%                      (default 10); rows with fewer are left unchanged.
%     'MinRowCoverage' fraction of the tissue rows that must have enough
%                      background (default 0.5). Below it (tissue fills the
%                      field of view) nothing is changed: correcting only
%                      some rows would itself create a row pattern.
%     'Dilate'         guard distance, px, between the detected tissue and
%                      the background (default 8)
%     'RowSigma'       sigma, rows, of the across-row smooth removed from the
%                      estimate (default 4); Inf = subtract the raw estimate
%
%   Rows next to a gap (tissue rows skipped for lack of background) are left
%   unchanged too, up to 2*RowSigma rows from it: there the across-row smooth
%   sees one side only, so scattered light is not cancelled and is subtracted
%   from the tissue. In the Fig 3 rat this drew a line across the APD80 map
%   (rows 100-101 next to the gap 69-99, +2.7 ms; fixed 2026-12-26).
%
%   OUTPUTS
%     x      corrected stack (unchanged if info.applied is false)
%     info   struct: .applied, .reason, .rows_corrected, .rows_total,
%            .rows_near_gap (rows left unchanged beside a gap),
%            .tissue_row_coverage, .background_px, .tissue_px,
%            .row_noise_rms (median over corrected rows of the std over time
%            of the removed offset, input units), .background (mask used)
%
%   METHOD (automatic background)
%     Per-pixel temporal std of the 5-frame moving mean (signal and slow
%     fluctuations; shot noise mostly averaged out); Otsu threshold on its
%     log; tissue = largest connected component, holes filled; background =
%     everything farther than 'Dilate' px from the tissue, excluding the
%     3-px frame border. A median is used across the row so a few tissue
%     pixels mistaken for background do not bias the estimate.

    p = inputParser;
    p.addParameter('Background',     [],  @(v) isempty(v) || islogical(v) || isnumeric(v));
    p.addParameter('MinBackground',  10,  @(v) isscalar(v) && v >= 1);
    p.addParameter('MinRowCoverage', 0.5, @(v) isscalar(v) && v >= 0 && v <= 1);
    p.addParameter('Dilate',         8,   @(v) isscalar(v) && v >= 0);
    p.addParameter('RowSigma',       4,   @(v) isscalar(v) && v > 0);
    p.parse(varargin{:});
    o = p.Results;

    [R, C, T] = size(x);
    info = struct('applied', false, 'reason', '', 'rows_corrected', 0, 'rows_total', R, ...
                  'rows_near_gap', 0, ...
                  'tissue_row_coverage', NaN, 'background_px', 0, 'tissue_px', NaN, ...
                  'row_noise_rms', NaN, 'background', []);
    if T < 3 || R < 2 || C < 2
        info.reason = 'stack too small';  return;
    end

    finite = all(isfinite(x), 3);
    if isempty(o.Background)
        s = std(movmean(x, 5, 3), 0, 3);
        ok = finite & s > 0;
        if nnz(ok) < 100, info.reason = 'too few valid pixels';  return; end
        Ls = log(s(ok));  v = (Ls - min(Ls)) / max(max(Ls) - min(Ls), eps);
        hi = false(R, C);  hi(ok) = v > graythresh(v);
        tissue = bwareafilt(imfill(hi, 'holes'), 1);
        bg = ~imdilate(tissue, strel('disk', o.Dilate)) & ok;
        e = min(3, floor(min(R, C) / 4));
        bg(:, [1:e, end-e+1:end]) = false;  bg([1:e, end-e+1:end], :) = false;
    else
        bg = logical(o.Background) & finite;
        tissue = ~imdilate(bg, strel('disk', 1)) & finite;
    end
    info.background = bg;  info.background_px = nnz(bg);  info.tissue_px = nnz(tissue);

    nbg  = sum(bg, 2);
    rows = find(nbg >= o.MinBackground);
    trow = any(tissue, 2);
    info.tissue_row_coverage = mean(nbg(trow) >= o.MinBackground);
    if isempty(rows) || (any(trow) && info.tissue_row_coverage < o.MinRowCoverage)
        info.reason = sprintf('background covers %.0f%% of the tissue rows (< %.0f%%)', ...
                              100 * info.tissue_row_coverage, 100 * o.MinRowCoverage);
        return;
    end

    off = nan(R, T);                                      % rows x frames
    for r = rows'
        c = find(bg(r, :));
        B = reshape(x(r, c, :), numel(c), T);             % bg pixels x frames
        off(r, :) = median(B - median(B, 2), 1);
    end
    if isfinite(o.RowSigma)
        % across-row smooth (normalized: rows without an estimate do not count)
        h = exp(-0.5 * ((-ceil(3 * o.RowSigma):ceil(3 * o.RowSigma))' / o.RowSigma).^2);
        w = double(isfinite(off(:, 1)));  o0 = off;  o0(~isfinite(o0)) = 0;
        sm = conv2(o0, h, 'same') ./ max(conv2(w, h, 'same'), eps);
        off = off - sm;

        % rows beside a gap in the tissue rows: one-sided smooth, not usable
        % (the frame border, never estimated, does not count as a gap)
        e   = min(3, floor(min(R, C) / 4));
        gap = trow & w == 0;  gap([1:e, end-e+1:end]) = false;
        if any(gap)
            g = ceil(2 * o.RowSigma);
            near = conv(double(gap), ones(2*g + 1, 1), 'same') > 0.5 & w > 0;
            off(near, :) = NaN;
            rows = rows(~near(rows));  info.rows_near_gap = nnz(near);
            if isempty(rows), info.reason = 'every row is beside a gap';  return; end
        end
    end
    off(~isfinite(off)) = 0;
    x = x - reshape(off, R, 1, T);
    info.applied = true;  info.rows_corrected = numel(rows);
    info.row_noise_rms = median(std(off(rows, :), 0, 2));
end
