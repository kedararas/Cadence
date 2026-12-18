function jobs = cadence_discover_raw(raw_root, processed_root, metrics_root, o)
%CADENCE_DISCOVER_RAW  List the raw recordings under raw_root as pipeline jobs.
%
%   jobs = cadence_discover_raw(raw_root, processed_root, metrics_root, o)
%
%   Every folder under raw_root (any depth) holding .tif or .gsh files is a
%   recording folder; cadence_raw_plan splits legacy multi-recording folders.
%   The recording folder's PARENT path (job.rel_folder) is mirrored under the
%   output roots, and is the EXPERIMENT a recording belongs to: the session
%   polarity prior and the hand-drawn tissue masks (cadence_draw_masks) are
%   both kept per rel_folder.
%
%   o carries the fields cadence_batch_pipeline parses (any missing one takes
%   the pipeline default): Folders, Files, NormalizeZT, ConvertedSubdir,
%   ConditionedSubdir, LightsOnHour, ArrhythmiaPattern.  metrics_root may be
%   '' when only the recording list is needed.
%
%   Jobs come ordered by ZT, experiment number, relative folder, then run,
%   with arrhythmia-tagged recordings last within their folder.
%
%   (Moved out of cadence_batch_pipeline, unchanged, 2026-12-18, so the
%   mask-drawing tool lists exactly the recordings the pipeline will run.)
%
%   See also cadence_batch_pipeline, cadence_raw_plan, cadence_draw_masks.

    if nargin < 4, o = struct(); end
    def = struct('Folders', {{}}, 'Files', {{}}, 'NormalizeZT', true, 'ConvertedSubdir', 'converted', ...
                 'ConditionedSubdir', 'conditioned', 'LightsOnHour', 6, ...
                 'ArrhythmiaPattern', '(?i)a[r]{1,2}[rh]?h?y+t?h?m');
    fn = fieldnames(def);
    for k = 1:numel(fn)
        if ~isfield(o, fn{k}), o.(fn{k}) = def.(fn{k}); end
    end
    o.Folders = cellstr(o.Folders);  o.Folders = o.Folders(~cellfun(@isempty, o.Folders));
    o.Files   = cellstr(o.Files);    o.Files   = o.Files(~cellfun(@isempty, o.Files));
    raw_root = char(raw_root);  processed_root = char(processed_root);  metrics_root = char(metrics_root);
    jobs = struct('source', {}, 'file', {}, 'zt_folder', {}, 'rat_folder', {}, 'zt_out', {}, ...
                  'out_dir', {}, 'metrics_file', {}, 'rel_folder', {}, ...
                  'raw_folder', {}, 'raw_entry', {}, 'acquired_at', {}, 'mat_base', {}, 'converted_file', {}, 'conditioned_file', {});
    folders = strrep(o.Folders, '\', '/');
    folders = regexprep(folders, '/+$', '');

    listing = [dir(fullfile(raw_root, '**', '*.gsh')); dir(fullfile(raw_root, '**', '*.tif'))];
    listing = listing(~[listing.isdir]);
    listing = listing(~startsWith({listing.name}, '.'));
    rec_folders = unique({listing.folder});
    for c = 1:numel(rec_folders)
        folder = rec_folders{c};
        rel = relative_folder(raw_root, folder);
        if any(cellfun(@(q) startsWith(q, '.'), strsplit(rel, '/'))), continue; end   % hidden dirs
        if ~isempty(folders)
            hit = false;
            for f = 1:numel(folders)
                if strcmp(rel, folders{f}) || startsWith(rel, [folders{f} '/']), hit = true; break; end
            end
            if ~hit, continue; end
        end
        rel_parent = regexprep(rel, '(^|/)[^/]*$', '');
        out_rel = rel_parent;
        if o.NormalizeZT
            out_rel = regexprep(out_rel, '(^|/)(ZT\d+)[^/]*', '$1$2');
        end

        plan = cadence_raw_plan(folder);
        for e = 1:numel(plan)
            base = plan(e).mat_base;
            if ~isempty(o.Files) && ~any(cellfun(@(pt) ~isempty(regexp(base, pt, 'once')), o.Files))
                continue;
            end
            j = struct();
            j.file             = [base '-conditioned.mat'];
            j.conditioned_file = fullfile(processed_root, char(o.ConditionedSubdir), rel_parent, j.file);
            j.source           = j.conditioned_file;
            j.converted_file   = fullfile(processed_root, char(o.ConvertedSubdir), rel_parent, [base '.mat']);
            j.raw_folder       = folder;
            j.raw_entry        = plan(e);
            j.acquired_at      = char(cadence_acquisition_time(plan(e)));   % camera time stamp: header only, no conversion
            j.mat_base         = base;
            m = cadence_parse_recording_name(j.source, o.LightsOnHour);
            j.zt_folder  = char(m.zt_folder);
            j.rat_folder = char(m.rat_folder);
            if isnan(m.ZT), j.zt_out = ''; else, j.zt_out = sprintf('ZT%d', m.ZT); end
            j.out_dir      = fullfile(metrics_root, out_rel);
            j.metrics_file = fullfile(j.out_dir, [base '-metrics.mat']);
            j.rel_folder   = rel_parent;
            jobs(end+1) = orderfields(j, jobs); %#ok<AGROW>
        end
    end
    % order: ZT number, experiment number, relative folder, run number (as cadence_batch_extract)
    if ~isempty(jobs)
        % Recordings tagged as arrhythmia go last within their folder, so their
        % session's paced recordings set the polarity prior first.
        key = zeros(numel(jobs), 4);  relk = cell(numel(jobs), 1);
        for j = 1:numel(jobs)
            m = cadence_parse_recording_name(jobs(j).source, o.LightsOnHour);
            en = regexp(char(m.experiment), '\d+', 'match', 'once');
            tagged = ~isempty(o.ArrhythmiaPattern) && ~isempty(regexp(jobs(j).file, o.ArrhythmiaPattern, 'once'));
            key(j,:) = [nz(m.ZT), nz(str2double(en)), double(tagged), nz(m.run)];
            relk{j} = jobs(j).rel_folder;
        end
        [~, ord] = sortrows([num2cell(key(:,1)), num2cell(key(:,2)), relk, num2cell(key(:,3)), num2cell(key(:,4))]);
        jobs = jobs(ord);
    end
end


function rel = relative_folder(root, folder)
    root = char(root); folder = char(folder);
    if ~endsWith(root, filesep), root = [root filesep]; end
    if startsWith(folder, root), rel = folder(numel(root)+1:end); else, rel = ''; end
    rel = strrep(rel, filesep, '/');
    rel = regexprep(rel, '^/+|/+$', '');
end

function v = nz(v)
    if isempty(v) || isnan(v), v = 1e9; end
end
