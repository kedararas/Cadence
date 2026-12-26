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
%   independent from row to row. The smooth part is therefore taken out first:
%   per frame, each background pixel minus the Gaussian smooth of the
%   background pixels above and below it in the same COLUMN ('RowSigma'); the
%   row's offset is the median of what is left. Skipping this takes a few % of
%   tissue signal out of each row and shortened Ca durations by ~2 ms.
%
%   The smooth is done per column, before the row median, because the set of
%   background columns changes from row to row. Smoothing the row medians
%   instead (used until 2026-12-26) turns such a change into a step in the
%   scattered light, which was subtracted from the tissue and drew horizontal
%   lines in the maps (Fig 3 rat: APD80 +2.7 ms at rows 100-101, beside rows
%   with no usable background; CaTD80 +1.2 ms at row 108, where the background
%   goes from 38 to 47 px).
%
%   INPUTS
%     x      [rows x cols x frames] stack (any stage; denoise_svd applies it
%            to its reconstruction)
%
%   Name/Value
%     'Background'     [rows x cols] logical: pixels with no tissue signal.
%                      Default: detected from the data (see METHOD).
%     'MinBackground'  background pixels a row needs to be corrected
%                      (default 10); rows with fewer are left unchanged. Only
%                      pixels with background both above and below them in
%                      their column count (see METHOD).
%     'MinRowCoverage' fraction of the tissue rows that must have enough
%                      background (default 0.5). Below it (tissue fills the
%                      field of view) nothing is changed: correcting only
%                      some rows would itself create a row pattern.
%     'Dilate'         guard distance, px, between the detected tissue and
%                      the background (default 8)
%     'RowSigma'       sigma, rows, of the smooth along each column (default
%                      4); Inf = no smooth, subtract the raw row median
%
%   OUTPUTS
%     x      corrected stack (unchanged if info.applied is false)
%     info   struct: .applied, .reason, .rows_corrected, .rows_total,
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
%
%     A background pixel is used only if the smooth has background on both
%     sides of it: at least 60% of the full kernel weight above it and below
%     it. With background on one side only, scattered light, which falls off
%     with distance from the heart, is not cancelled.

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

    use = bg;                                             % background pixels that count
    if isfinite(o.RowSigma)
        n = ceil(3 * o.RowSigma);  h = exp(-0.5 * ((-n:n)' / o.RowSigma).^2);
        w = double(bg);  one = sum(h(1:n));               % full weight of one side
        side = @(k) conv2(w, k, 'same') >= 0.6 * one;
        use = bg & side([h(1:n); zeros(n+1, 1)]) & side([zeros(n+1, 1); h(n+2:end)]);
        W = conv2(w, h, 'same');
    end

    nbg  = sum(use, 2);
    rows = find(nbg >= o.MinBackground);
    trow = any(tissue, 2);
    info.tissue_row_coverage = mean(nbg(trow) >= o.MinBackground);
    if isempty(rows) || (any(trow) && info.tissue_row_coverage < o.MinRowCoverage)
        info.reason = sprintf('background covers %.0f%% of the tissue rows (< %.0f%%)', ...
                              100 * info.tissue_row_coverage, 100 * o.MinRowCoverage);
        return;
    end

    % background pixels x frames, each minus its temporal median and minus the
    % smooth along its column
    px = find(bg);  [pr, pc] = ind2sub([R, C], px);
    B  = reshape(x, R * C, T);  B = B(px, :);
    B  = B - median(B, 2);
    if isfinite(o.RowSigma)
        for c = unique(pc)'
            k = find(pc == c);  q = pr(k);
            Y = zeros(R, T, 'like', B);  Y(q, :) = B(k, :);
            sm = conv2(Y, h, 'same');
            B(k, :) = B(k, :) - sm(q, :) ./ W(q, c);
        end
    end

    off = nan(R, T);                                      % rows x frames
    use = use(px);
    for r = rows'
        off(r, :) = median(B(pr == r & use, :), 1);
    end
    off(~isfinite(off)) = 0;
    x = x - reshape(off, R, 1, T);
    info.applied = true;  info.rows_corrected = numel(rows);
    info.row_noise_rms = median(std(off(rows, :), 0, 2));
end
