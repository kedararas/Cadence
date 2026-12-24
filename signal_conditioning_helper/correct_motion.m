function data = correct_motion(data, f, ref_frame, varargin)
%CORRECT_MOTION  Motion-correct one camera of a cmos_all_data struct.
%
%   data = correct_motion(data, 'CAM1', ref_frame)
%   data = correct_motion(data, 'CAM1', ref_frame, Name, Value, ...)
%
%   Registers every frame of data.CAM<n> to frame ref_frame with
%   trackCardiacMotion (Name/Value pairs are passed on to it). Used by the
%   Signal Conditioning app and by cadence_condition_data, on the RAW frames,
%   before drift correction.
%
%   The tracker follows the static tissue texture, so it needs absolute
%   fluorescence. SciMedia .gsd files do not store that: frame 0 is a
%   background image (kept as CAM<n>_raw_image by GSDconverter_BVW) and every
%   later frame is the CHANGE from it. For those recordings the background is
%   added before tracking and subtracted again afterwards, so the corrected
%   stack keeps its original scale. Recordings that already hold absolute
%   fluorescence (.tif) are tracked as they are.

    v   = double(data.(f));
    bg  = 0;
    img = [f '_raw_image'];
    if isfield(data, img) && isequal(size(data.(img)), [size(v, 1), size(v, 2)])
        b = double(data.(img));
        bright = b >= prctile(b(:), 75);
        % differential frames average near zero where the background is bright
        m = mean(v, 3);
        if median(abs(m(bright))) < 0.5 * median(b(bright)), bg = b; end
    end
    data.(f) = double(trackCardiacMotion(v + bg, 'RefFrame', ref_frame, varargin{:})) - bg;
end
