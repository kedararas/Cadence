function bg = cadence_raw_background(entry)
%CADENCE_RAW_BACKGROUND  Background frame of every camera, read without converting.
%
%   bg = cadence_raw_background(entry)
%
%   entry is one element of cadence_raw_plan(folder).  Returns a 1 x ncam
%   cell of double images, each in exactly the orientation and size of the
%   converted CAM<n> maps, so a mask drawn on it can be handed to
%   cadence_extract_features (option Masks):
%     .gsh/.gsd  frame 0 of the .gsd (the camera's raw background frame, the
%                same pixels as cmos_all_data.CAM<n>_raw_image), cropped to
%                the actual-pixel ROI and transposed as GSDconverter_BVW does
%     .tif       the first frame of the volume (what CAM<n>_image is made
%                from, before its 0-255 rescale)
%   Only the header and one frame are read (milliseconds per camera), so the
%   masks for a whole study can be drawn before anything is converted.  A
%   camera that cannot be read gives [] (cadence_convert_raw also continues
%   without it).
%
%   See also cadence_draw_masks, cadence_convert_raw, GSDconverter_BVW.

    cams = entry.cam_names;
    bg = cell(1, numel(cams));
    for c = 1:numel(cams)
        try
            if strcmp(entry.ext, 'tif')
                bg{c} = double(imread(fullfile(entry.folder, cams{c}), 1));
            else
                bg{c} = gsd_frame0(entry.folder, cams{c});
            end
        catch
            bg{c} = [];
        end
    end
end


function img = gsd_frame0(folder, file_name)
% Frame 0 of a SciMedia .gsd: the geometry block at byte 256 and the pixel
% block at byte 972, read and reshaped exactly as GSDconverter_BVW does.
    [~, name] = fileparts(file_name);
    fid = fopen(fullfile(folder, [name '.gsd']), 'r', 'l');
    if fid == -1, error('cadence_raw_background:open', 'Cannot open %s.gsd', name); end
    c = onCleanup(@() fclose(fid));
    fseek(fid, 256, 'bof');
    g = fread(fid, 6, 'short');          % X, Y, X skipped, Y skipped, X actual, Y actual
    nx = g(1); ny = g(2);
    fseek(fid, 972, 'bof');
    px = fread(fid, nx * ny, 'int16');
    if numel(px) ~= nx * ny, error('cadence_raw_background:short', '%s.gsd is truncated', name); end
    f0 = reshape(px, nx, ny);
    f0 = f0(g(3)+1 : g(3)+g(5), g(4)+1 : g(4)+g(6));
    img = double(f0');
end
