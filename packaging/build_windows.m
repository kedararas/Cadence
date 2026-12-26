function build_windows(version, outDir, varargin)
%BUILD_WINDOWS  Build the CADENCE Windows app and installer with MATLAB Compiler.
%
%   build_windows                        % version 1.0.4, output C:\CADENCE_build
%   build_windows('1.0.4')
%   build_windows('1.0.4', 'D:\builds\cadence')
%   build_windows('1.0.4', [], 'DryRun', true)   % source + path checks only, no compile
%   build_windows('1.0.4', [], 'Repo', 'C:\src\Cadence')
%
%   Run on Windows with MATLAB R2025b and MATLAB Compiler installed
%   (check: which mcc). MATLAB Compiler cannot cross-compile, so the macOS
%   app is built separately on a Mac (distribution/v<version>/build_mac.m).
%
%   Options (name-value)
%     'Repo'    the CADENCE repository or exported source folder. Default: the
%               folder above this file (this file is in packaging/).
%     'DryRun'  true = prepare the source and run the path checks, then stop.
%               Runs on any platform; use it to check a machine before the
%               10-minute build.
%
%   What it does
%     1. Source = the release tag, not the working copy. In a git checkout it
%        exports tag v<version> with `git archive` into <outDir>\src and builds
%        from there, so commits made after the release (on main or any branch)
%        never reach the build, whatever is checked out. The tag must exist
%        locally (git fetch --tags). Without git, Repo must be a source folder
%        exported for this version (packaging/export_source.sh --ref v<version>):
%        its CITATION.cff version must match, and an EXPORT_INFO.txt next to it,
%        if present, must name the tag.
%     2. Puts ONLY that source's root and helper folders on the path, and checks
%        that compute_lat_50 and denoise_svd each resolve to exactly one file
%        inside it. Build output (distribution/, release/) and Claude worktrees
%        (.claude/) hold full copies of the code, some encrypted; on the path,
%        the compiler could bundle them instead of the source.
%     3. Builds CADENCE.exe with the six helper folders listed explicitly as
%        additional files. The automatic dependency scan missed
%        GSDconverter_BVW (Data Conversion's .gsd reader) on Windows, so
%        nothing is left to the scan. The macOS build bundles the same six
%        folders. runtime_anchor.m keeps the Runtime add-ons those of v1.0.3
%        (this needs the Computer Vision Toolbox on the build computer).
%     4. Packages CADENCE_Installer_Windows.exe (MATLAB Runtime downloaded at
%        install time). The name matches the release notes and README.
%     5. Prints the build-log checks, compares the required Runtime products
%        with the v1.0.3 macOS build, prints the installer's SHA-256, and
%        writes <outDir>\BUILD_INFO.txt (version, tag commit, MATLAB release,
%        products, checksum).
%
%   Settings mirror the macOS build: installer splash Logo_v3.png, installer
%   logo Sidebar.png, and the launcher's images bundled. The icon is the
%   square cadence_icon_map_1024.png; the non-square
%   cadence_icon_illustrator.png left the default icon, and MATLAB cannot
%   read the repo's .ico (its images are PNG-compressed).
%
%   After a rebuild in the same folder, File Explorer may keep showing a
%   cached (default) icon for CADENCE.exe; copy it to a new name to check.
%
%   The installer is not code-signed, so Windows SmartScreen shows an
%   "unrecognized app" warning (More info -> Run anyway).
%   See WINDOWS_BUILD_CHECKLIST.md for signing.

    if nargin < 1 || isempty(version), version = '1.0.4'; end
    if nargin < 2 || isempty(outDir),  outDir  = 'C:\CADENCE_build'; end
    opt = struct('Repo', fileparts(fileparts(mfilename('fullpath'))), 'DryRun', false);
    for k = 1:2:numel(varargin)
        name = validatestring(varargin{k}, fieldnames(opt));
        opt.(name) = varargin{k + 1};
    end
    version = char(version);  outDir = char(outDir);  repo = char(opt.Repo);
    tag = ['v' version];

    if ~opt.DryRun
        if ~ispc
            error('build_windows:platform', 'Run this on Windows; the macOS app is built by build_mac.m on a Mac.');
        end
        if isempty(which('mcc'))
            error('build_windows:compiler', 'MATLAB Compiler is not installed (which mcc is empty).');
        end
    end

    helpers = {'utils', 'signal_conditioning_helper', 'feature_extraction_helper', ...
               'conduction_velocity_helper', 'arrhythmia_dynamics_helper', 'validation_helper'};

    % ---- 1. source = the release tag ------------------------------------------
    if ~isfolder(outDir), mkdir(outDir); end
    [src, commit] = release_source(repo, tag, version, outDir);
    fprintf('Version  : %s\nSource   : %s\nCommit   : %s\n', version, src, commit);

    % ---- 2. clean path: source root + helper folders only ---------------------
    restoredefaultpath;
    addpath(src);
    for k = 1:numel(helpers)
        h = fullfile(src, helpers{k});
        if ~isfolder(h), error('build_windows:source', 'Helper folder missing from the source: %s', h); end
        addpath(genpath(h));
    end
    for fn = {'compute_lat_50', 'denoise_svd'}
        hits = which(fn{1}, '-all');
        if numel(hits) ~= 1 || ~startsWith(hits{1}, src)
            error('build_windows:path', '%s resolves to %d file(s); expected exactly 1 inside %s.', fn{1}, numel(hits), src);
        end
    end
    fprintf('Path     : clean (source root + %d helper folders)\n', numel(helpers));
    if opt.DryRun
        fprintf('Dry run: source and path checks passed; nothing compiled.\n');
        return
    end

    % ---- 3. build ---------------------------------------------------------
    buildDir = fullfile(outDir, 'build');
    pkgDir   = fullfile(outDir, 'package');
    for d = {buildDir, pkgDir}
        if isfolder(d{1}), rmdir(d{1}, 's'); end            % no stale files from an earlier build
    end
    exeIcon = fullfile(src, 'assets', 'cadence_icon_map_1024.png');
    extra   = [{fullfile(src, 'Logo_v3.png'), fullfile(src, 'Sidebar.png'), ...
                fullfile(src, 'assets', 'cadence_icon_illustrator.png'), ...
                fullfile(src, 'packaging', 'runtime_anchor.m')}, ...
               fullfile(src, helpers)];
    here = pwd;  back = onCleanup(@() cd(here));
    cd(src);                                                % bundle paths relative to the source root

    r = compiler.build.standaloneWindowsApplication(fullfile(src, 'Cadence.mlapp'), ...
        'ExecutableName', 'CADENCE', 'ExecutableVersion', version, ...
        'ExecutableIcon', exeIcon, 'AdditionalFiles', extra, ...
        'OutputDir', buildDir, 'Verbose', 'on');

    % ---- 4. installer -------------------------------------------------------
    compiler.package.installer(r, 'ApplicationName', 'CADENCE', 'Version', version, ...
        'InstallerName', 'CADENCE_Installer_Windows', 'AuthorName', 'Kedar Aras', ...
        'InstallerIcon', exeIcon, ...
        'InstallerSplash', fullfile(src, 'Logo_v3.png'), ...
        'InstallerLogo', fullfile(src, 'Sidebar.png'), ...
        'RuntimeDelivery', 'web', 'OutputDir', pkgDir);

    % ---- 5. checks and record ------------------------------------------------
    fprintf('\nBuild checks (%s):\n', buildDir);
    report(fullfile(buildDir, 'unresolvedSymbols.txt'), 'unresolved symbols');
    report(fullfile(buildDir, 'mccExcludedFiles.log'),  'excluded files');
    products = runtime_products(fullfile(buildDir, 'requiredMCRProducts.txt'));
    installer = fullfile(pkgDir, 'CADENCE_Installer_Windows.exe');
    sha = sha256(installer);
    fprintf('  installer: %s\n  SHA-256  : %s\n', installer, sha);

    fid = fopen(fullfile(outDir, 'BUILD_INFO.txt'), 'w');
    fprintf(fid, 'CADENCE %s Windows build\n', version);
    fprintf(fid, 'Built    : %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
    fprintf(fid, 'Source   : tag %s, commit %s\n', tag, commit);
    fprintf(fid, 'MATLAB   : %s\n', version_string());
    fprintf(fid, 'Runtime products: %s\n', strjoin(products, ' '));
    fprintf(fid, 'Installer: CADENCE_Installer_Windows.exe\nSHA-256  : %s\n', sha);
    fclose(fid);
    fprintf('  record   : %s\n', fullfile(outDir, 'BUILD_INFO.txt'));
    fprintf('Next: install on a PC without MATLAB and take one recording through all five modules.\n');
end


function [src, commit] = release_source(repo, tag, version, outDir)
% Export the tag with git archive; without git, accept a folder exported for this version.
    [st, ~] = system(sprintf('git -C "%s" rev-parse --is-inside-work-tree', repo));
    if st == 0
        [st, commit] = system(sprintf('git -C "%s" rev-parse -q --verify "refs/tags/%s^{commit}"', repo, tag));
        commit = strtrim(commit);
        if st ~= 0 || isempty(commit)
            error('build_windows:tag', ['Tag %s is not in %s. Run "git fetch --tags" there, ' ...
                  'or pass the version that was tagged.'], tag, repo);
        end
        src = fullfile(outDir, 'src');
        if isfolder(src), rmdir(src, 's'); end
        zipFile = fullfile(outDir, sprintf('CADENCE_%s_source.zip', tag));
        [st, msg] = system(sprintf('git -C "%s" archive --format=zip -o "%s" %s', repo, zipFile, tag));
        if st ~= 0, error('build_windows:archive', 'git archive failed: %s', msg); end
        unzip(zipFile, src);
        delete(zipFile);
        commit = commit(1:min(7, end));
    else
        % no git: an exported source folder (export_source.sh --ref <tag>)
        src = repo;  commit = 'unknown (no git)';
        cff = fullfile(src, 'CITATION.cff');
        if ~isfile(cff), error('build_windows:source', 'Not a git checkout and no CITATION.cff in %s.', src); end
        v = regexp(fileread(cff), '(?m)^version:\s*"([^"]+)"', 'tokens', 'once');
        if isempty(v) || ~strcmp(v{1}, version)
            error('build_windows:version', 'CITATION.cff in %s says version %s, not %s.', src, ...
                  char(string(v)), version);
        end
        info = fullfile(fileparts(src), 'EXPORT_INFO.txt');
        if isfile(info)
            t = fileread(info);
            m = regexp(t, 'Git ref\s*:\s*(\S+) \(commit (\w+)\)', 'tokens', 'once');
            if isempty(m) || ~strcmp(m{1}, tag)
                error('build_windows:version', '%s was not exported from tag %s (export it with --ref %s).', ...
                      src, tag, tag);
            end
            commit = m{2};
        else
            warning('build_windows:noinfo', ['No git and no EXPORT_INFO.txt: cannot confirm %s is exactly ' ...
                    'tag %s (CITATION.cff version matches).'], src, tag);
        end
    end
end


function products = runtime_products(file)
% Required MATLAB Runtime products; compared with the v1.0.3 macOS build.
    mac = {'35000', '35002', '35003', '35010', '35108', '35117', '35119', '35160', '35196'};
    products = {};
    if ~isfile(file), fprintf('  runtime products: list not found\n'); return; end
    products = regexp(fileread(file), '\d+', 'match');
    fprintf('  runtime products: %s\n', strjoin(products, ' '));
    extra = setdiff(products, mac);  missing = setdiff(mac, products);
    if isempty(extra) && isempty(missing)
        fprintf('  runtime products: same as the v1.0.3 macOS build\n');
    else
        fprintf('  runtime products differ from the v1.0.3 macOS build: extra [%s], missing [%s]\n', ...
                strjoin(extra, ' '), strjoin(missing, ' '));
    end
end


function h = sha256(file)
    md = java.security.MessageDigest.getInstance('SHA-256');
    fid = fopen(file, 'r');  c = onCleanup(@() fclose(fid));
    while true
        b = fread(fid, 2^24, '*uint8');
        if isempty(b), break; end
        md.update(typecast(b, 'int8'));
    end
    h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2).', 1, []));
end


function s = version_string()
    s = ['R' version('-release')];
end


function report(file, what)
% A clean log has only its header line(s); anything more is listed.
    if ~isfile(file), fprintf('  %s: log not found\n', what); return; end
    lines = splitlines(strtrim(fileread(file)));
    body  = lines(~startsWith(lines, {'Path', 'Excluded Files'}) & strlength(strtrim(lines)) > 0);
    if isempty(body)
        fprintf('  %s: none (clean)\n', what);
    else
        fprintf('  %s: %d line(s), see %s\n', what, numel(body), file);
    end
end
