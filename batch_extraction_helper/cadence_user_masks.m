function varargout = cadence_user_masks(action, varargin)
%CADENCE_USER_MASKS  Hand-drawn tissue masks for the batch: files, lookup, fit check.
%
%   One mask per EXPERIMENT and camera, drawn once with cadence_draw_masks
%   before the batch runs, replaces the adaptive SNR mask for every
%   recording of that experiment (cadence_extract_features option Masks).
%   An experiment is the folder that holds the recording folders
%   (raw_root/ZT2_8am/R2/<rec>/ -> 'ZT2_8am/R2'), the unit of the session
%   polarity prior -- SPLIT BY SLICE: every cardiac slice is its own
%   experiment even when its recordings share a folder with other slices of
%   the same heart and time point, so a slice tag in the recording name
%   (CS2, CS_2, Slice2) or culture chamber (M2Ch5, Ch5) is added to the key:
%   '4-30-2026-Human-D0' + ..._Human12_D0_CS2_1000ms_3v -> '4-30-2026-Human-D0/CS2'
%   'Pig1C2_CT26_CS_D6'  + ..._D6_CT26_Pig2C2_M2Ch5_2000ms_3v -> 'Pig1C2_CT26_CS_D6/M2Ch5'
%   (the same slice at another culture time is another folder, so another
%   experiment: it was re-mounted).
%   A recording whose heart moved can get its own mask (scope 'recording'),
%   which wins over the experiment's.
%
%   Files (mask_root defaults to <processed_root>/masks in the pipeline)
%     <mask_root>/<experiment>/CAM<n>_tissue_mask.mat              experiment mask
%     <mask_root>/<experiment>/recordings/<rec>/CAM<n>_tissue_mask.mat   one recording
%     <mask_root>/.../CAM<n>_tissue_mask.png                        outline preview
%     <mask_root>/.../previous/                                    replaced files, time-stamped
%     <mask_root>/mask_index.csv                                   every mask file
%   Each .mat holds
%     tissue_mask   logical rows x cols, the metric-map geometry ([] when mode 'auto')
%     mode          'drawn' | 'auto' (the user chose the adaptive SNR mask for this camera)
%     scope         'experiment' | 'recording'
%     experiment, recording (the recording it was drawn on), cam, image_size
%     reference_background  that recording's raw background frame (for the fit check)
%     ops           the outlines (kind, mode add|subtract, position x=col, y=row)
%     drawn_by, drawn_on, display_settings, format (1)
%
%   Actions
%     P   = cadence_user_masks('paths', mask_root, experiment, rec, cam)
%           .experiment / .recording file names (they need not exist)
%     key = cadence_user_masks('reckey', job)      recording key (mat base name)
%     g   = cadence_user_masks('group', job)       experiment key (folder [+ /CS<n>])
%     M   = cadence_user_masks('lookup', mask_root, job, ncam)
%           .masks{cam} logical or [], .label (see 'label'), .cams(k) per
%           camera: cam, mode, scope, file, drawn_on, recording, reference_background
%     lab = cadence_user_masks('label', mask_root, job)
%           what a recording would be extracted with, e.g.
%           "CAM1 drawn exp 2026-12-18 10:21:07; CAM2 drawn exp 2026-12-18 10:22:40",
%           or "adaptive" when no camera has a mask file.  Stored in the
%           medians 'Mask' column; Resume redoes a recording whose stored
%           label differs (a mask drawn, redrawn or removed since).
%     F   = cadence_user_masks('fit', ref, img, opts)
%           does the mask still sit on the heart?  ref = the background frame
%           the mask was drawn on, img = this recording's.
%           .shift      [rows cols] img relative to ref (phase correlation,
%                       sub-pixel); .shift_px rounded, [0 0] below 1 px
%           .r_edge, .r_edge_aligned  correlation of the edge images
%                       (gradient magnitude) as they are / after the shift
%           .r          intensity correlation (for the record only)
%           .alignable  DRIFT: 1 px <= shift < opts.MoveFrac (3%) of the
%                       frame (8 px at 256, 3 px at 100) and the edge images
%                       match after it (r_edge_aligned >= opts.AlignMinR, 0.9,
%                       and better than before) -> the outline follows it
%           .moved      MOVED (= .warn): shift >= 3% of the frame, a change a
%                       shift does not explain (rotation, repositioning after
%                       a cannula came off, another view), or no match within
%                       opts.MaxShift (40 px).  Flagged; the outline is not
%                       moved: give that recording its own mask.  A few px of
%                       drift is not flagged (the outline's job is to keep
%                       the scattered-light halo out, not pixel precision).
%           .text       one line for the log / medians 'Mask_fit' column
%     m   = cadence_user_masks('shift', mask, shift_px)   outline moved by whole pixels
%     T   = cadence_user_masks('check', mask_root, jobs, cams)
%           BEFORE a run: every recording whose heart MOVED relative to the
%           frame its experiment mask was drawn on, and that has no mask of
%           its own (raw jobs: background frames read from the raw files,
%           milliseconds each).  Columns Experiment, Recording, Cam, Fit.
%     T   = cadence_user_masks('status', mask_root, jobs, cams)
%           one row per experiment and camera: Experiment, Recordings, Cam,
%           Status (drawn | auto | missing), Drawn_on, Recording_masks
%     cadence_user_masks('index', mask_root)       rebuild mask_index.csv
%     fn  = cadence_user_masks('save', mask_root, S)
%           write one mask file (and its .png preview, drawn masks only),
%           moving an existing one to previous/ first; rebuilds the index.
%           S: experiment, recording (drawn on), cam, scope, mode,
%           tissue_mask, ops, reference_background, drawn_by, and optional
%           display_settings, source.  Used by cadence_draw_masks.
%     cadence_user_masks('delete', mask_root, file)   move a mask file to previous/
%
%   See also cadence_draw_masks, cadence_batch_pipeline, cadence_batch_extract,
%   cadence_extract_features.

    switch lower(action)
        case 'paths',  varargout{1} = mask_paths(varargin{:});
        case 'reckey', varargout{1} = rec_key(varargin{:});
        case 'group',  varargout{1} = group_key(varargin{:});
        case 'lookup', varargout{1} = lookup(varargin{:});
        case 'label',  varargout{1} = label(varargin{:});
        case 'fit',    varargout{1} = fit(varargin{:});
        case 'shift',  varargout{1} = shift_mask(varargin{:});
        case 'check',  varargout{1} = check_moved(varargin{:});
        case 'status', varargout{1} = status(varargin{:});
        case 'index',  write_index(varargin{:});
        case 'save',   varargout{1} = save_mask(varargin{:});
        case 'delete', delete_mask(varargin{:});
        otherwise, error('cadence_user_masks:action', 'Unknown action "%s".', action);
    end
end


% =========================================================================
function P = mask_paths(mask_root, experiment, rec, cam)
    edir = fullfile(char(mask_root), strrep(char(experiment), '/', filesep));
    nm = sprintf('CAM%d_tissue_mask.mat', cam);
    P.experiment = fullfile(edir, nm);
    P.recording  = '';
    if ~isempty(rec), P.recording = fullfile(edir, 'recordings', char(rec), nm); end
end

function k = rec_key(job)
    if isfield(job, 'mat_base') && ~isempty(job.mat_base)
        k = char(job.mat_base);
    else
        k = regexprep(char(job.file), '(-conditioned)?\.mat$', '');
    end
end

function g = group_key(job)
% the experiment a recording's mask belongs to: its folder, plus the slice
% tag when the name carries one (each slice is its own experiment)
    g = char(job.rel_folder);
    r = rec_key(job);  tags = {};
    % numbered slice: CS2, CS_2, Slice2 (human, pig slices sharing a folder)
    t = regexp(r, '(?i)(?<![A-Za-z0-9])(CS|slice)[ _-]?(\d+)(?![0-9])', 'tokens', 'once');
    if ~isempty(t), tags{end+1} = sprintf('%s%s', upper(t{1}), t{2}); end
    % culture chamber: M2Ch5 / Ch5 (pig slice culture, one slice per chamber;
    % the folder Pig1C2_CT26_CS_D6 holds M2Ch2, M2Ch5, M2Ch7)
    t = regexp(r, '(?i)(?<![A-Za-z0-9])((?:M\d+)?Ch\d+)(?![0-9])', 'tokens', 'once');
    if ~isempty(t), tags{end+1} = t{1}; end
    if isempty(tags), return; end
    tag = strjoin(tags, '_');
    if isempty(g), g = tag; else, g = [g '/' tag]; end
end

% =========================================================================
function [file, scope] = find_file(mask_root, job, cam)
% the recording's own mask wins over the experiment's
    file = '';  scope = '';
    if isempty(mask_root), return; end
    P = mask_paths(mask_root, group_key(job), rec_key(job), cam);
    if ~isempty(P.recording) && isfile(P.recording), file = P.recording; scope = 'recording';
    elseif isfile(P.experiment), file = P.experiment; scope = 'experiment'; end
end

function lab = label(mask_root, job, ncam)
    if nargin < 3 || isempty(ncam), ncam = 4; end
    parts = {};
    for cam = 1:ncam
        [file, scope] = find_file(mask_root, job, cam);
        if isempty(file), continue; end
        S = load(file, 'mode', 'drawn_on');
        parts{end+1} = sprintf('CAM%d %s %s %s', cam, S.mode, tern(strcmp(scope, 'recording'), 'rec', 'exp'), S.drawn_on); %#ok<AGROW>
    end
    if isempty(parts), lab = "adaptive"; else, lab = string(strjoin(parts, '; ')); end
end

function M = lookup(mask_root, job, ncam)
    M.masks = cell(1, ncam);
    M.cams = struct('cam', {}, 'mode', {}, 'scope', {}, 'file', {}, 'drawn_on', {}, ...
                    'recording', {}, 'reference_background', {});
    for cam = 1:ncam
        [file, scope] = find_file(mask_root, job, cam);
        if isempty(file), continue; end
        S = load(file);
        c = struct('cam', cam, 'mode', S.mode, 'scope', scope, 'file', file, 'drawn_on', S.drawn_on, ...
                   'recording', S.recording, 'reference_background', S.reference_background);
        M.cams(end+1) = c;
        if strcmp(S.mode, 'drawn'), M.masks{cam} = logical(S.tissue_mask); end
    end
    M.label = label(mask_root, job, ncam);
end

% =========================================================================
function F = fit(ref, img, opts)
% Translation of img relative to ref by phase correlation (imregcorr; exact to
% a fraction of a pixel on known shifts of a background frame).  The shift is
% CONFIRMED on edge images (gradient magnitude of the smoothed frames), which
% carry the heart's outline: plain intensity correlation stays ~0.99 whatever
% the position (smooth frames whose brightness changes between recordings),
% so it cannot tell a real shift from a wrong one.  Test data, two recordings
% of one experiment: shift +6.5/-6.0 px, edge r 0.81 -> 0.97 after the shift.
    if nargin < 3, opts = struct(); end
    W  = getf(opts, 'MaxShift', 40);
    ra = getf(opts, 'AlignMinR', 0.9);      % edge correlation needed after the shift
    % DRIFT vs MOVED: a few px is acceptable (Kedar, 2026-12-18: the outline's
    % job is to keep the scatter halo out), but a heart that was repositioned
    % (cannula off, knocked) must be flagged.  Threshold 3% of the frame:
    % 8 px at 256 px (rat/rabbit, ~0.6 mm), 3 px at 100 px (LV wedge, 1.5 mm).
    ws = getf(opts, 'MoveFrac', 0.03) * max(size(ref));
    F = struct('r', NaN, 'r_edge', NaN, 'r_edge_aligned', NaN, 'shift', [NaN NaN], 'shift_px', [0 0], ...
               'alignable', false, 'moved', false, 'warn', true, 'text', '');
    if isempty(ref) || isempty(img)
        F.text = 'no background frame to compare';  return;
    end
    if ~isequal(size(ref), size(img))
        F.text = sprintf('frame size differs (mask %dx%d, recording %dx%d)', size(ref), size(img));  return;
    end
    ref = double(ref);  img = double(img);
    F.r = ncorr(ref, img);
    if isnan(F.r), F.text = 'flat background frame';  return; end
    try
        tf = imregcorr(img, ref, 'translation');       % moves img onto ref
        t = tf.T(3, 1:2);                              % [x y]
        F.shift = -[t(2) t(1)];                        % img = ref moved by shift [rows cols]
    catch
        F.text = 'registration failed CHECK';  return;
    end
    if max(abs(F.shift)) > W
        F.moved = true;
        F.text = sprintf('MOVED: no match within %d px (repositioned or another view?) CHECK', W);  return;
    end
    er = edges(ref);  ei = edges(img);
    F.r_edge = ncorr(er, ei);
    F.r_edge_aligned = ncorr(imtranslate(er, fliplr(F.shift), 'FillValues', 0), ei);
    if max(abs(F.shift)) >= 1, F.shift_px = round(F.shift); end      % sub-pixel jitter: leave the outline
    big = max(abs(F.shift)) >= ws;
    explained = F.r_edge_aligned >= ra && F.r_edge_aligned > F.r_edge;
    % drift: a small shift the edges confirm -> the outline follows it
    F.alignable = ~big && any(F.shift_px ~= 0) && explained;
    % moved: a big shift, or a change a shift does not explain (rotation,
    % repositioning, another view) -> flagged; the outline is NOT moved
    F.moved = big || (~explained && F.r_edge < ra);
    F.warn = F.moved;
    F.text = sprintf('shift %+.1f/%+.1f px (rows/cols), edge r %.2f -> %.2f after shift', F.shift, F.r_edge, F.r_edge_aligned);
    if F.moved, F.text = ['MOVED: ' F.text ' CHECK']; end
end

function e = edges(x)
    e = imgradient(imgaussfilt(x, 2));
end

function m = shift_mask(mask, shift_px)
% the outline moved by whole pixels; pixels moved in from outside are not tissue
    m = imtranslate(double(mask), fliplr(shift_px), 'nearest', 'FillValues', 0) > 0.5;
end

function r = ncorr(a, b)
    a = a - mean(a(:));  b = b - mean(b(:));
    den = sqrt(sum(a(:).^2) * sum(b(:).^2));
    if den == 0, r = NaN; else, r = sum(a(:) .* b(:)) / den; end
end

% =========================================================================
function T = status(mask_root, jobs, cams)
    if nargin < 3, cams = []; end
    rels = arrayfun(@group_key, jobs, 'UniformOutput', false);
    [~, first] = unique(rels, 'stable');
    T = table('Size', [0 6], 'VariableTypes', {'string', 'double', 'double', 'string', 'string', 'double'}, ...
              'VariableNames', {'Experiment', 'Recordings', 'Cam', 'Status', 'Drawn_on', 'Recording_masks'});
    for e = first(:)'
        rel = rels{e};
        in = strcmp(rels, rel);
        ncam = 1;
        if isfield(jobs, 'raw_entry')
            ncam = max(arrayfun(@(j) numel(j.raw_entry.cam_names), jobs(in)));
        end
        cc = 1:ncam;  if ~isempty(cams), cc = intersect(cams(:)', cc); end
        for cam = cc
            P = mask_paths(mask_root, rel, '', cam);
            st = "missing";  on = "";
            if isfile(P.experiment)
                S = load(P.experiment, 'mode', 'drawn_on');
                st = string(S.mode);  on = string(S.drawn_on);
            end
            nrec = 0;
            for j = find(in)
                Q = mask_paths(mask_root, rel, rec_key(jobs(j)), cam);
                nrec = nrec + isfile(Q.recording);
            end
            T(end+1, :) = {string(rel), nnz(in), cam, st, on, nrec}; %#ok<AGROW>
        end
    end
end

function T = check_moved(mask_root, jobs, cams)
    if nargin < 3, cams = []; end
    T = table('Size', [0 4], 'VariableTypes', {'string', 'string', 'double', 'string'}, ...
              'VariableNames', {'Experiment', 'Recording', 'Cam', 'Fit'});
    if ~isfield(jobs, 'raw_entry'), return; end
    rels = arrayfun(@group_key, jobs, 'UniformOutput', false);
    for e = unique(rels, 'stable')
        in = find(strcmp(rels, e{1}));
        ncam = max(arrayfun(@(j) numel(j.raw_entry.cam_names), jobs(in)));
        cc = 1:ncam;  if ~isempty(cams), cc = intersect(cams(:)', cc); end
        for cam = cc
            P = mask_paths(mask_root, e{1}, '', cam);
            if ~isfile(P.experiment), continue; end
            S = load(P.experiment, 'mode', 'recording', 'reference_background');
            if ~strcmp(S.mode, 'drawn'), continue; end
            for j = in
                key = rec_key(jobs(j));
                if strcmp(key, S.recording), continue; end
                Q = mask_paths(mask_root, e{1}, key, cam);
                if isfile(Q.recording), continue; end            % has its own mask
                bg = cadence_raw_background(jobs(j).raw_entry);
                img = [];  if numel(bg) >= cam, img = bg{cam}; end
                F = fit(S.reference_background, img);
                if F.warn                                     % moved, or no usable frame
                    T(end+1, :) = {string(e{1}), string(key), cam, string(F.text)}; %#ok<AGROW>
                end
            end
        end
    end
end

function write_index(mask_root)
    L = dir(fullfile(mask_root, '**', 'CAM*_tissue_mask.mat'));
    L = L(~contains({L.folder}, [filesep 'previous']));
    T = table('Size', [0 10], 'VariableTypes', [repmat({'string'}, 1, 5), {'double', 'double', 'double', 'string', 'string'}], ...
              'VariableNames', {'Experiment', 'Scope', 'Recording', 'Cam', 'Mode', 'Mask_px', 'Frame_frac', 'Image_rows', 'Drawn_by', 'Drawn_on'});
    for k = 1:numel(L)
        S = load(fullfile(L(k).folder, L(k).name), 'experiment', 'scope', 'recording', 'cam', 'mode', ...
                 'tissue_mask', 'image_size', 'drawn_by', 'drawn_on');
        n = nnz(S.tissue_mask);  fr = n / prod(S.image_size);
        T(end+1, :) = {string(S.experiment), string(S.scope), string(S.recording), "CAM" + S.cam, string(S.mode), ...
                       n, fr, S.image_size(1), string(S.drawn_by), string(S.drawn_on)}; %#ok<AGROW>
    end
    T = sortrows(T, {'Experiment', 'Scope', 'Recording', 'Cam'});
    cadence_write_table(T, fullfile(mask_root, 'mask_index.csv'), @(s) []);
end

% =========================================================================
function fn = save_mask(mask_root, S)
    rec = '';  if strcmp(S.scope, 'recording'), rec = S.recording; end
    P = mask_paths(mask_root, S.experiment, rec, S.cam);
    fn = P.experiment;  if strcmp(S.scope, 'recording'), fn = P.recording; end
    fdir = fileparts(fn);
    if ~isfolder(fdir), mkdir(fdir); end
    if isfile(fn), retire(fn, ''); end
    mode = char(S.mode);
    if strcmp(mode, 'drawn')
        tissue_mask = logical(S.tissue_mask);  ops = S.ops;
        if ~any(tissue_mask(:)), error('cadence_user_masks:empty', 'The outline is empty.'); end
        if ~isequal(size(tissue_mask), size(S.reference_background))
            error('cadence_user_masks:size', 'Mask and background frame differ in size.');
        end
    elseif strcmp(mode, 'auto')
        tissue_mask = false(0, 0);  ops = struct('kind', {}, 'mode', {}, 'position', {});
    else
        error('cadence_user_masks:mode', 'mode must be ''drawn'' or ''auto''.');
    end
    % text as char (not string objects) so the files also load in Python (scipy)
    scope = char(S.scope); experiment = char(S.experiment); recording = char(S.recording);
    cam = S.cam; reference_background = double(S.reference_background);
    image_size = size(reference_background);
    drawn_by = char(S.drawn_by); drawn_on = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    display_settings = getf(S, 'display_settings', struct()); source = char(getf(S, 'source', ''));
    format = 1;
    save(fn, 'tissue_mask', 'mode', 'scope', 'experiment', 'recording', 'cam', 'image_size', ...
        'reference_background', 'ops', 'drawn_by', 'drawn_on', 'display_settings', 'source', 'format');
    if strcmp(mode, 'drawn')
        [~, b] = fileparts(fn);
        imwrite(preview(reference_background, tissue_mask), fullfile(fdir, [b '.png']));
    end
    write_index(mask_root);
end

function delete_mask(mask_root, fn)
    if isfile(fn), retire(fn, '_deleted'); end
    write_index(mask_root);
end

function retire(fn, tag)
% move fn (and its .png) to previous/ with a time stamp
    [fdir, b] = fileparts(fn);
    pdir = fullfile(fdir, 'previous');  if ~isfolder(pdir), mkdir(pdir); end
    stamp = [char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) tag];
    movefile(fn, fullfile(pdir, [b '_' stamp '.mat']));
    png = fullfile(fdir, [b '.png']);
    if isfile(png), movefile(png, fullfile(pdir, [b '_' stamp '.png'])); end
end

function rgb = preview(img, mask)
% gray background (log view, 0.5-99.8th percentile) with the outline in yellow
    v = log(max(img - min(img(:)), 0) + 0.02 * (max(img(:)) - min(img(:))) + eps);
    lim = prctile(v(:), [0.5 99.8]);
    g = min(max((v - lim(1)) / max(lim(2) - lim(1), eps), 0), 1);
    edge = bwperim(mask);
    r = g; gg = g; b = g;
    r(edge) = 1; gg(edge) = 0.85; b(edge) = 0;
    rgb = cat(3, r, gg, b);
    if size(rgb, 1) < 400, rgb = imresize(rgb, 400 / size(rgb, 1), 'nearest'); end
end

% =========================================================================
function v = getf(s, f, d)
    if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function v = tern(c, a, b)
    if c, v = a; else, v = b; end
end
