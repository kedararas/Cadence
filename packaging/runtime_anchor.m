function runtime_anchor()
%RUNTIME_ANCHOR  Keeps the Computer Vision runtime add-on in the compiled app.
%   Never called. Both builds list it as an additional file; the pragma below is
%   all it is for.
%
%   Image Processing functions CADENCE uses (imdilate, imwarp, imregdemons) need
%   a component that MATLAB Runtime ships only in the Computer Vision or the Image
%   Acquisition add-on. With neither named, R2025b picks Image Acquisition, and the
%   app then refuses to start on a computer whose Runtime was installed for v1.0.3
%   or earlier ("installed MATLAB Runtime is not compatible"). Naming a Computer
%   Vision function keeps the add-on list the same as in v1.0.3.
%   Running from source does not need the Computer Vision Toolbox; building does.
%#function detectSURFFeatures
end
