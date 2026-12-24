function bg = motion_background(data, f)
%MOTION_BACKGROUND  Background image to add to camera f before motion tracking.
%
%   bg = motion_background(data, 'CAM1')
%
%   The tracker follows the static tissue texture, so it needs absolute
%   fluorescence. SciMedia .gsd files store the CHANGE from a background image
%   (CAM<n>_raw_image, kept by GSDconverter_BVW): that image is returned.
%   Recordings that already hold absolute fluorescence (.tif) return 0.
%   Used by correct_motion and cadence_beat_motion.
    v   = data.(f);
    bg  = 0;
    img = [f '_raw_image'];
    if isfield(data, img) && isequal(size(data.(img)), [size(v, 1), size(v, 2)])
        b = double(data.(img));
        bright = b >= prctile(b(:), 75);
        % differential frames average near zero where the background is bright
        m = mean(double(v), 3);
        if median(abs(m(bright))) < 0.5 * median(b(bright)), bg = b; end
    end
end
