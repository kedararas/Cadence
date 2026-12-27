function varargout = cadence_draw_masks(raw_root, processed_root, varargin)
%CADENCE_DRAW_MASKS  Draw one tissue mask per experiment and camera, before the batch runs.
%
%   cadence_draw_masks(raw_root)                     masks in <raw_root>_processed/masks
%   cadence_draw_masks(raw_root, processed_root)     masks in <processed_root>/masks
%   cadence_draw_masks(raw_root, processed_root, Name, Value, ...)
%   fig = cadence_draw_masks(...)
%
%   WHY.  The adaptive SNR mask is a threshold, and scattered light from the
%   heart passes it (the R2 validation found 484 of 3,596 marks off the
%   tissue).  A hand-drawn outline is the reference for which pixels image
%   tissue.  The heart stays mounted through an experiment, so ONE outline per
%   experiment and camera covers all of its recordings: draw them all here
%   (a few minutes each), then start the batch and leave it (it needs no one).
%
%   WHAT IS AN EXPERIMENT.  The folder that holds the recording folders, as in
%   the session polarity prior: raw_root/ZT2_8am/R2/<recording>/<camera files>
%   -> experiment 'ZT2_8am/R2'.  Each cardiac SLICE is its own experiment,
%   even when slices of one heart and time point share a folder: a slice tag
%   in the recording name (CS2, Slice2) or its culture chamber (M2Ch5) is
%   added -> '4-30-2026-Human-D0/CS2', 'Pig1C2_CT26_CS_D6/M2Ch5'.  The list shows every experiment found under
%   raw_root (the same recordings cadence_batch_pipeline will run) with one
%   line per camera.
%
%   WINDOW
%     list                one line per experiment and camera:
%                         [x] drawn  [a] automatic (SNR) chosen  [ ] not yet;
%                         +n = n recordings with their own mask;
%                         !n MOVED = n recordings where the heart moved since
%                         the mask was drawn (repositioned, cannula off,
%                         knocked) and that have no mask of their own: open
%                         "Check all recordings", give each its own mask
%     Draw on recording   which recording's background frame to draw on
%                         (default: the experiment's first paced recording).
%                         Shown and stored with the mask, for the fit check.
%     Mask applies to     the whole experiment, or this recording only (for a
%                         recording where the heart moved; it wins over the
%                         experiment's mask)
%     Add / Subtract      freehand (press, drag, release) or polygon (click
%                         vertices, double-click to close); Esc cancels.
%                         Subtract cuts out an electrode, cannula or bubble.
%     Undo / Clear        drop the last outline / start the key again
%     Copy from CAM<n-1>  start from the previous camera's saved outline
%                         (cameras are rarely pixel-aligned: check it)
%     Use automatic mask  record that this camera keeps the adaptive SNR mask
%     Check all recordings  the outline on every recording of the experiment,
%                         where the batch will put it: a heart that drifted
%                         (a plain shift, edge images match after it) gets
%                         the outline moved with it (dashed = as drawn). Red =
%                         check: moved and a shift does not explain it; give
%                         that recording its own mask.
%     Delete saved mask   moves the file to previous/ (the key is open again)
%     Log scale, contrast change the view only, never the mask.
%   Turn the axes zoom/pan off (axes toolbar) before drawing.
%
%   The window shows only the raw background frame (no maps, no SNR mask),
%   read straight from the raw files: nothing has to be converted first.
%
%   Name/Value options
%     'MaskRoot'     where the masks go (default <processed_root>/masks, where
%                    cadence_batch_pipeline looks for them)
%     'Cams'         cameras to draw, e.g. [1 2] (default: every camera the
%                    experiment's recordings have).  Leave out NOT USED cameras.
%     'Folders', 'Files', 'NormalizeZT', 'LightsOnHour', 'ArrhythmiaPattern'
%                    as cadence_batch_pipeline, so the same recordings are listed
%     'DrawnBy'      initials pre-filled in "Drawn by" (saved with every mask)
%     'Jobs'         job struct array to use instead of walking raw_root
%
%   Output files: see cadence_user_masks.  Re-saving a key moves the old
%   file to previous/ with a time stamp, so nothing is overwritten.
%
%   Then run the batch as usual (cadence_pipeline_ui, TISSUE MASK = DRAWN, or
%   cadence_batch_pipeline(raw, proc, met, 'UserMasks', 'require')).
%
%   Requires the Image Processing Toolbox (drawfreehand, drawpolygon, normxcorr2).
%
%   See also cadence_user_masks, cadence_batch_pipeline, cadence_pipeline_ui.

    if nargin < 2, processed_root = ''; end
    p = inputParser;
    p.addParameter('MaskRoot', '', @(x) ischar(x) || isstring(x));
    p.addParameter('Cams', [], @isnumeric);
    p.addParameter('Folders', {}, @(x) iscellstr(x) || isstring(x) || ischar(x));
    p.addParameter('Files', {}, @(x) iscellstr(x) || isstring(x) || ischar(x));
    p.addParameter('NormalizeZT', true, @islogical);
    p.addParameter('LightsOnHour', 6, @isnumeric);
    p.addParameter('ArrhythmiaPattern', '(?i)a[r]{1,2}[rh]?h?y+t?h?m', @(x) ischar(x) || isstring(x));
    p.addParameter('DrawnBy', '', @(x) ischar(x) || isstring(x));
    p.addParameter('Jobs', [], @(x) isempty(x) || isstruct(x));
    p.parse(varargin{:});
    o = p.Results;

    raw_root = regexprep(char(raw_root), '[\\/]+$', '');
    if isempty(processed_root)
        [par, nm] = fileparts(raw_root);
        processed_root = fullfile(par, [nm '_processed']);
    end
    mask_root = char(o.MaskRoot);
    if isempty(mask_root), mask_root = fullfile(char(processed_root), 'masks'); end
    if ~exist('compute_lat_50', 'file'), cadence_batch_paths(); end

    if isempty(o.Jobs)
        jobs = cadence_discover_raw(raw_root, processed_root, '', o);
    else
        jobs = o.Jobs(:)';
    end
    if isempty(jobs), error('cadence_draw_masks:none', 'No raw recordings found under %s', raw_root); end

    % ---- experiments and keys --------------------------------------------------
    rels = arrayfun(@(j) cadence_user_masks('group', j), jobs, 'UniformOutput', false);   % folder [+ /CS<n>]
    [~, first] = unique(rels, 'stable');
    E = struct('rel', {}, 'idx', {}, 'ncam', {});
    for ie = first(:)'
        in = find(strcmp(rels, rels{ie}));
        nc = 1;
        if isfield(jobs, 'raw_entry'), nc = max(arrayfun(@(j) numel(j.raw_entry.cam_names), jobs(in))); end
        E(end+1) = struct('rel', rels{ie}, 'idx', in, 'ncam', nc); %#ok<AGROW>
    end
    K = struct('e', {}, 'cam', {});
    for ie = 1:numel(E)
        cc = 1:E(ie).ncam;  if ~isempty(o.Cams), cc = intersect(o.Cams(:)', cc); end
        for ic = cc, K(end+1) = struct('e', ie, 'cam', ic); end %#ok<AGROW>
    end
    nK = numel(K);
    if nK == 0, error('cadence_draw_masks:none', 'No cameras to draw (check ''Cams'').'); end
    if ~isfolder(mask_root), mkdir(mask_root); end

    % ---------------- state ----------------
    st = struct('k', 0, 'rec', 0, 'scope', 'experiment', 'img', [], 'mask', [], ...
                'ops', struct('kind', {}, 'mode', {}, 'position', {}), 'dirty', false, 'viewSize', []);
    cache = containers.Map('KeyType', 'double', 'ValueType', 'any');

    % ---------------- window ----------------
    fig = figure('Name', sprintf('CADENCE tissue masks: %d experiments, %d recordings (%s)', numel(E), numel(jobs), mask_root), ...
        'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', 'Units', 'normalized', ...
        'Position', [0.05 0.07 0.88 0.85], 'Color', 'w', 'CloseRequestFcn', @onClose);
    ax = axes(fig, 'Units', 'normalized', 'Position', [0.02 0.04 0.58 0.88]);
    axtoolbar(ax, {'zoomin', 'zoomout', 'pan', 'restoreview'});
    titleH = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.02 0.93 0.58 0.06], ...
        'BackgroundColor', 'w', 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');

    x0 = 0.62; w = 0.36; bw = w / 2 - 0.005; h = 0.04; gap = 0.007;
    list = uicontrol(fig, 'Style', 'listbox', 'Units', 'normalized', 'Position', [x0 0.62 w 0.36], ...
        'FontName', 'Menlo', 'FontSize', 10, 'Callback', @(s, ~) gotoKey(s.Value));
    y = 0.575;
    uicontrol(fig, 'Style', 'text', 'String', 'Draw on recording', 'Units', 'normalized', 'Position', [x0 y 0.09 0.025], ...
        'BackgroundColor', 'w', 'HorizontalAlignment', 'left', 'FontWeight', 'bold');
    recP = uicontrol(fig, 'Style', 'popupmenu', 'String', {' '}, 'Units', 'normalized', 'Position', [x0 + 0.09 y w - 0.09 0.03], ...
        'Callback', @(s, ~) setRec(s.Value));
    y = y - 0.04;
    uicontrol(fig, 'Style', 'text', 'String', 'Mask applies to', 'Units', 'normalized', 'Position', [x0 y 0.09 0.025], ...
        'BackgroundColor', 'w', 'HorizontalAlignment', 'left', 'FontWeight', 'bold');
    scopeP = uicontrol(fig, 'Style', 'popupmenu', 'String', {'the whole experiment (all its recordings)', 'this recording only (the heart moved)'}, ...
        'Units', 'normalized', 'Position', [x0 + 0.09 y w - 0.09 0.03], 'Callback', @(s, ~) setScope(s.Value));
    y = y - h - 0.01;
    btn('Add (freehand)',      x0,            y, @(~, ~) draw('freehand', 'add'));
    btn('Add (polygon)',       x0 + bw + 0.01, y, @(~, ~) draw('polygon', 'add'));
    y = y - h - gap;
    btn('Subtract (freehand)', x0,            y, @(~, ~) draw('freehand', 'subtract'));
    btn('Subtract (polygon)',  x0 + bw + 0.01, y, @(~, ~) draw('polygon', 'subtract'));
    y = y - h - gap;
    btn('Undo',  x0,            y, @(~, ~) undo());
    btn('Clear', x0 + bw + 0.01, y, @(~, ~) clearMask());
    y = y - h - gap;
    copyB = btn('Copy from previous camera', x0, y, @(~, ~) copyPrev());
    btn('Use automatic mask (this camera)', x0 + bw + 0.01, y, @(~, ~) saveAuto());
    y = y - h - 0.015;
    logChk = uicontrol(fig, 'Style', 'checkbox', 'String', 'Log scale', 'Value', 1, 'Units', 'normalized', ...
        'Position', [x0 y 0.07 h], 'BackgroundColor', 'w', 'Callback', @(~, ~) render());
    uicontrol(fig, 'Style', 'text', 'String', 'Contrast low / high %', 'Units', 'normalized', ...
        'Position', [x0 + 0.075 y + 0.01 0.085 0.025], 'BackgroundColor', 'w', 'HorizontalAlignment', 'left');
    loS = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 50, 'Value', 0.5, 'Units', 'normalized', ...
        'Position', [x0 + 0.165 y + 0.012 0.09 0.025], 'Callback', @(~, ~) render());
    hiS = uicontrol(fig, 'Style', 'slider', 'Min', 50, 'Max', 100, 'Value', 99.8, 'Units', 'normalized', ...
        'Position', [x0 + 0.26 y + 0.012 0.09 0.025], 'Callback', @(~, ~) render());
    y = y - h;
    showChk = uicontrol(fig, 'Style', 'checkbox', 'String', 'Show my outline', 'Value', 1, 'Units', 'normalized', ...
        'Position', [x0 y 0.12 h], 'BackgroundColor', 'w', 'Callback', @(~, ~) render());
    uicontrol(fig, 'Style', 'text', 'String', 'Drawn by', 'Units', 'normalized', 'Position', [x0 + 0.17 y + 0.008 0.05 0.025], ...
        'BackgroundColor', 'w', 'HorizontalAlignment', 'left');
    byE = uicontrol(fig, 'Style', 'edit', 'String', char(o.DrawnBy), 'Units', 'normalized', 'Position', [x0 + 0.22 y + 0.005 0.07 0.035]);
    y = y - h - 0.015;
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Save', 'FontWeight', 'bold', 'Units', 'normalized', ...
        'Position', [x0 y bw h], 'Callback', @(~, ~) saveMask());
    btn('Next without a mask', x0 + bw + 0.01, y, @(~, ~) nextOpen());
    y = y - h - gap;
    btn('Check all recordings of this experiment', x0, y, @(~, ~) checkAll());
    btn('Delete saved mask', x0 + bw + 0.01, y, @(~, ~) deleteMask());
    statusH = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [x0 0.005 w 0.07], ...
        'BackgroundColor', 'w', 'HorizontalAlignment', 'left', 'ForegroundColor', [0.2 0.2 0.6]);

    refreshList();
    nextOpen();
    % fig is shared with the callbacks below: never clear it, only return it if asked
    if nargout > 0, varargout{1} = fig; end

    % ======================================================================
    function b = btn(label, x, yy, cb)
        b = uicontrol(fig, 'Style', 'pushbutton', 'String', label, 'Units', 'normalized', ...
            'Position', [x yy bw h], 'Callback', cb);
    end

    function P = paths(k, rec)
        if nargin < 2, rec = st.rec; end
        key = '';
        if rec > 0, key = cadence_user_masks('reckey', jobs(rec)); end
        P = cadence_user_masks('paths', mask_root, E(K(k).e).rel, key, K(k).cam);
    end

    function f = currentFile(k)
        P = paths(k);
        if strcmp(st.scope, 'recording'), f = P.recording; else, f = P.experiment; end
    end

    function s = expName(e)
        s = E(e).rel;  if isempty(s), s = '(top level)'; end
    end

    function refreshList()
        s = strings(nK, 1);
        for i = 1:nK
            P = cadence_user_masks('paths', mask_root, E(K(i).e).rel, '', K(i).cam);
            mark = '[ ]';
            if isfile(P.experiment)
                S = load(P.experiment, 'mode');
                mark = tern(strcmp(S.mode, 'auto'), '[a]', '[x]');
            end
            nrec = 0;
            for j = E(K(i).e).idx
                Q = cadence_user_masks('paths', mask_root, E(K(i).e).rel, cadence_user_masks('reckey', jobs(j)), K(i).cam);
                nrec = nrec + isfile(Q.recording);
            end
            nmv = movedCount(i);
            s(i) = sprintf('%3d %s %-30s CAM%d %3d rec%s%s', i, mark, expName(K(i).e), K(i).cam, numel(E(K(i).e).idx), ...
                tern(nrec > 0, sprintf('  +%d', nrec), ''), tern(nmv > 0, sprintf('  !%d MOVED', nmv), ''));
        end
        list.String = cellstr(s);
        if st.k > 0, list.Value = st.k; end
    end

    function n = movedCount(i)
    % recordings of this key whose heart moved since the experiment mask was
    % drawn and that have no mask of their own (cadence_user_masks 'check')
        n = 0;
        if ~isfield(jobs, 'raw_entry'), return; end
        Tm = cadence_user_masks('check', mask_root, jobs(E(K(i).e).idx), K(i).cam);
        n = height(Tm);
    end

    function done = keyDone(i)
        P = cadence_user_masks('paths', mask_root, E(K(i).e).rel, '', K(i).cam);
        done = isfile(P.experiment);
    end

    function img = background(j, cam)
        if ~isKey(cache, j)
            bg = {};
            if isfield(jobs, 'raw_entry') && ~isempty(jobs(j).raw_entry)
                bg = cadence_raw_background(jobs(j).raw_entry);
            end
            cache(j) = bg;
        end
        bg = cache(j);
        img = [];
        if numel(bg) >= cam, img = bg{cam}; end
        if isempty(img)                                  % no raw entry: a converted / conditioned v7.3 file
            for f = {'converted_file', 'conditioned_file', 'source'}
                if ~isfield(jobs, f{1}) || ~isfile(jobs(j).(f{1})), continue; end
                for fld = {'_raw_image', '_image'}
                    try
                        img = double(h5read(jobs(j).(f{1}), sprintf('/cmos_all_data/CAM%d%s', cam, fld{1})));
                        return;
                    catch
                    end
                end
            end
        end
    end

    function gotoKey(k)
        if k == st.k, return; end
        if st.dirty && ~confirm('Unsaved changes on this key will be lost. Switch anyway?'), list.Value = st.k; return; end
        st.k = k; list.Value = k;
        e = K(k).e;
        recs = E(e).idx;
        recP.String = arrayfun(@(j) cadence_user_masks('reckey', jobs(j)), recs, 'UniformOutput', false);
        st.scope = 'experiment'; scopeP.Value = 1;
        st.rec = recs(1);                                 % first paced recording (tagged ones sort last)
        P = paths(k);
        if isfile(P.experiment)                           % draw on the recording it was drawn on
            S = load(P.experiment, 'recording');
            hit = find(strcmp(recP.String, S.recording), 1);
            if ~isempty(hit), st.rec = recs(hit); end
        end
        recP.Value = find(recs == st.rec, 1);
        loadKey();
        copyB.Enable = tern(K(k).cam > 1, 'on', 'off');
        copyB.String = sprintf('Copy from CAM%d', max(K(k).cam - 1, 1));
    end

    function setRec(v)
        recs = E(K(st.k).e).idx;
        if recs(v) == st.rec, return; end
        if strcmp(st.scope, 'recording') && st.dirty && ~confirm('Unsaved changes on this recording''s mask will be lost. Switch anyway?')
            recP.Value = find(recs == st.rec, 1); return;
        end
        st.rec = recs(v);
        if strcmp(st.scope, 'recording')
            loadKey();
        else                                              % same experiment outline, another background
            st.img = background(st.rec, K(st.k).cam); st.viewSize = [];
            showTitle(); render();
        end
    end

    function setScope(v)
        new = tern(v == 1, 'experiment', 'recording');
        if strcmp(new, st.scope), return; end
        st.scope = new;
        if isfile(currentFile(st.k))
            if st.dirty && ~confirm('Load the saved mask for this choice (unsaved outline is lost)?')
                st.dirty = true; render(); return;
            end
            loadKey();
        else
            st.dirty = any(st.mask(:));                    % start from the outline on screen
            status(tern(strcmp(new, 'recording'), ...
                'This recording''s own mask: starting from the outline on screen. Edit it, then Save.', ...
                'Experiment mask: starting from the outline on screen.'));
            render();
        end
    end

    function loadKey()
        k = st.k;
        st.img = background(st.rec, K(k).cam);
        if isempty(st.img)
            st.mask = []; st.ops = st.ops([]); st.dirty = false;
            showTitle(); cla(ax);
            status('This camera''s background frame could not be read from the raw files.');
            return;
        end
        st.mask = false(size(st.img)); st.ops = st.ops([]); st.dirty = false; st.viewSize = [];
        f = currentFile(k);
        if isfile(f)
            S = load(f);
            if strcmp(S.mode, 'drawn') && isequal(size(S.tissue_mask), size(st.img))
                st.mask = logical(S.tissue_mask); st.ops = S.ops;
                status(sprintf('Saved %s mask loaded (%s, %s). Edits replace it on Save.', st.scope, S.drawn_by, S.drawn_on));
            elseif strcmp(S.mode, 'auto')
                status(sprintf('Saved choice: AUTOMATIC (SNR) mask for this camera (%s). Draw and Save to replace it.', S.drawn_on));
            else
                status('The saved mask does not match this frame size: draw it again.');
            end
        else
            status(sprintf('No %s mask yet for this key.', st.scope));
        end
        showTitle(); render();
    end

    function showTitle()
        k = st.k; e = K(k).e;
        titleH.String = sprintf('%d/%d   %s   CAM%d   drawing on %s   %d x %d px', k, nK, expName(e), K(k).cam, ...
            cadence_user_masks('reckey', jobs(st.rec)), size(st.img, 1), size(st.img, 2));
    end

    function v = viewImage(img)
        v = img;
        if logChk.Value, v = log(max(v - min(v(:)), 0) + 0.02 * (max(v(:)) - min(v(:))) + eps); end
    end

    function render()
        if isempty(st.img), return; end
        v = viewImage(st.img);
        lim = prctile(v(:), [loS.Value hiS.Value]);
        if lim(2) <= lim(1), lim(2) = lim(1) + eps; end
        xl = ax.XLim; yl = ax.YLim; keepView = isequal(st.viewSize, size(st.img));
        cla(ax);
        imagesc(ax, v, lim); colormap(ax, gray(256)); axis(ax, 'image', 'off'); hold(ax, 'on');
        if showChk.Value && any(st.mask(:))
            image(ax, cat(3, ones(size(st.mask)), ones(size(st.mask)) * 0.85, zeros(size(st.mask))), 'AlphaData', 0.18 * st.mask);
            contour(ax, double(st.mask), [0.5 0.5], 'Color', [1 0.85 0], 'LineWidth', 1.2);
        end
        hold(ax, 'off');
        if keepView, ax.XLim = xl; ax.YLim = yl; end
        st.viewSize = size(st.img);
        status(sprintf('%s mask: %s.  Outline %d px (%.1f%% of frame), %d outlines%s', st.scope, ...
            tern(isfile(currentFile(st.k)), 'saved', 'not saved'), nnz(st.mask), 100 * mean(st.mask(:)), ...
            numel(st.ops), tern(st.dirty, ', UNSAVED', '')));
    end

    function draw(kind, mode)
        if isempty(st.img), return; end
        zoom(fig, 'off'); pan(fig, 'off');
        col = tern(strcmp(mode, 'add'), [0 0.9 0], [1 0.2 0.2]);
        status(sprintf('Drawing (%s, %s) ... Esc cancels.', kind, mode));
        switch kind
            case 'freehand', r = drawfreehand(ax, 'Color', col, 'FaceAlpha', 0.1);
            case 'polygon',  r = drawpolygon(ax, 'Color', col, 'FaceAlpha', 0.1);
        end
        if ~isvalid(r) || isempty(r.Position) || size(r.Position, 1) < 3
            if isvalid(r), delete(r); end
            status('Cancelled.'); return
        end
        st.ops(end + 1) = struct('kind', kind, 'mode', mode, 'position', r.Position);
        delete(r);
        st.mask = replay(st.ops, size(st.img)); st.dirty = true; render();
    end

    function undo()
        if isempty(st.ops), return; end
        st.ops(end) = []; st.mask = replay(st.ops, size(st.img)); st.dirty = true; render();
    end

    function clearMask()
        if isempty(st.ops) && ~any(st.mask(:)), return; end
        if ~confirm('Clear the whole outline for this key?'), return; end
        st.ops = st.ops([]); st.mask = false(size(st.img)); st.dirty = true; render();
    end

    function copyPrev()
        k = st.k; cam = K(k).cam;
        if cam < 2 || isempty(st.img), return; end
        P = cadence_user_masks('paths', mask_root, E(K(k).e).rel, '', cam - 1);
        if ~isfile(P.experiment), status(sprintf('CAM%d has no saved experiment mask yet.', cam - 1)); return; end
        S = load(P.experiment);
        if ~strcmp(S.mode, 'drawn'), status(sprintf('CAM%d uses the automatic mask: nothing to copy.', cam - 1)); return; end
        if ~isequal(size(S.tissue_mask), size(st.img))
            status(sprintf('CAM%d is %dx%d, this camera %dx%d: cannot copy.', cam - 1, size(S.tissue_mask), size(st.img))); return;
        end
        st.mask = logical(S.tissue_mask); st.ops = S.ops; st.dirty = true; render();
        status(sprintf('Copied CAM%d''s outline. Cameras are rarely pixel-aligned: check the edge before saving.', cam - 1));
    end

    function ok = checkBy()
        ok = strtrim(string(byE.String)) ~= "";
        if ~ok, errordlg('Fill in "Drawn by" before saving.'); end
    end

    function saveMask()
        if st.k == 0 || isempty(st.img), return; end
        if ~any(st.mask(:)), errordlg('The outline is empty. Draw it, or use "Use automatic mask".'); return; end
        if ~checkBy(), return; end
        writeFile('drawn');
    end

    function saveAuto()
        if st.k == 0, return; end
        if ~checkBy(), return; end
        if ~confirm(sprintf('Record that CAM%d of %s keeps the AUTOMATIC (SNR) mask%s?', K(st.k).cam, expName(K(st.k).e), ...
                tern(strcmp(st.scope, 'recording'), ' for this recording', ''))), return; end
        writeFile('auto');
    end

    function writeFile(mode)
        k = st.k;
        S = struct('experiment', E(K(k).e).rel, 'recording', cadence_user_masks('reckey', jobs(st.rec)), ...
                   'cam', K(k).cam, 'scope', st.scope, 'mode', mode, 'tissue_mask', st.mask, 'ops', st.ops, ...
                   'reference_background', st.img, 'drawn_by', char(strtrim(string(byE.String))), ...
                   'display_settings', struct('log_scale', logical(logChk.Value), 'contrast_pct', [loS.Value hiS.Value]), ...
                   'source', '');
        if isfield(jobs, 'raw_folder'), S.source = jobs(st.rec).raw_folder; end
        try
            fn = cadence_user_masks('save', mask_root, S);
        catch ME
            errordlg(ME.message); return;
        end
        st.dirty = false; refreshList(); render();
        status(sprintf('Saved (%s, %s): %s', mode, st.scope, fn));
    end

    function deleteMask()
        fn = currentFile(st.k);
        if ~isfile(fn), status('Nothing saved for this choice.'); return; end
        if ~confirm(sprintf('Move the saved %s mask to previous/? The key is then open again.', st.scope)), return; end
        cadence_user_masks('delete', mask_root, fn);
        refreshList(); render();
        status('Moved to previous/.');
    end

    function checkAll()
        if st.k == 0 || isempty(st.img), return; end
        e = K(st.k).e; cam = K(st.k).cam; recs = E(e).idx;
        n = numel(recs); nc = ceil(sqrt(n)); nr = ceil(n / nc);
        f2 = figure('Name', sprintf('%s CAM%d: outline on every recording (reference %s)', expName(e), cam, ...
            cadence_user_masks('reckey', jobs(st.rec))), 'NumberTitle', 'off', 'Color', 'w');
        t = tiledlayout(f2, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
        nwarn = 0;
        for i = 1:n
            j = recs(i);
            img = background(j, cam);
            a = nexttile(t);
            if isempty(img), title(a, 'no frame'); axis(a, 'off'); continue; end
            imagesc(a, viewImage(img)); colormap(a, gray(256)); axis(a, 'image', 'off'); hold(a, 'on');
            F = cadence_user_masks('fit', st.img, img);
            if any(st.mask(:)) && isequal(size(st.mask), size(img))
                m = st.mask;
                if F.alignable && j ~= st.rec
                    contour(a, double(m), [0.5 0.5], '--', 'Color', [1 0.85 0], 'LineWidth', 0.6);
                    m = cadence_user_masks('shift', m, F.shift_px);
                end
                contour(a, double(m), [0.5 0.5], 'Color', [1 0.85 0], 'LineWidth', 1);
            end
            hold(a, 'off');
            nwarn = nwarn + (F.warn && j ~= st.rec);
            title(a, {strrep(cadence_user_masks('reckey', jobs(j)), '_', '\_'), F.text}, 'FontSize', 8, ...
                'Color', tern(F.warn && j ~= st.rec, [0.8 0 0], [0 0 0]));
        end
        status(sprintf(['%d of %d other recordings MOVED (red). Small drift (< 3%% of the frame) is followed in the batch (solid = used, dashed = as drawn). ' ...
            'Give a flagged one its own mask: pick it, choose "this recording only", draw, Save.'], nwarn, n - 1));
    end

    function nextOpen()
        order = [st.k + 1:nK, 1:st.k];
        for i = order
            if i >= 1 && ~keyDone(i), gotoKey(i); return; end
        end
        status('Every experiment and camera has a saved mask (or the automatic choice).');
        if st.k == 0, gotoKey(1); end
    end

    function status(s), statusH.String = s; drawnow limitrate; end

    function ok = confirm(q)
        ok = strcmp(questdlg(q, 'Tissue masks', 'Yes', 'No', 'No'), 'Yes');
    end

    function onClose(~, ~)
        if st.dirty && ~confirm('Unsaved changes on this key will be lost. Close anyway?'), return; end
        delete(fig);
    end
end


% =========================================================================
function m = replay(ops, sz)
    m = false(sz);
    for i = 1:numel(ops)
        p = ops(i).position;
        b = poly2mask(p(:, 1), p(:, 2), sz(1), sz(2));
        if strcmp(ops(i).mode, 'add'), m = m | b; else, m = m & ~b; end
    end
end

function v = tern(c, a, b)
    if c, v = a; else, v = b; end
end
