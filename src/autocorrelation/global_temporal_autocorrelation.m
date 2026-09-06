function result = global_temporal_autocorrelation(tifPath, varargin)
% Copyright (c) 2026 Zachary Gao Sun. All rights reserved.
% Repository: actomyosin-calorimetry-nonmonotonic-dissipation-project
%GLOBAL_TEMPORAL_AUTOCORRELATION Autocorrelate mean TIFF intensity.
%   RESULT = GLOBAL_TEMPORAL_AUTOCORRELATION(TIFPATH) reads a multipage
%   TIFF, spatially averages every frame, and computes the normalized
%   temporal autocorrelation. The caller supplies the data path at runtime.
%
%   Name-value options:
%       'MaxLag'    largest lag in frames (default: all lags)
%       'FrameTime' seconds per frame (default 1)
%       'ROI'       [xmin ymin width height] or [] (default [])
%       'UseSingle' store the intensity series as single (default true)
%       'MakePlot'  plot the result (default false)

    parser = inputParser;
    addParameter(parser, 'MaxLag', [], ...
        @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x >= 0));
    addParameter(parser, 'FrameTime', 1, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(parser, 'ROI', [], ...
        @(x) isempty(x) || (isnumeric(x) && numel(x) == 4));
    addParameter(parser, 'UseSingle', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'MakePlot', false, ...
        @(x) islogical(x) && isscalar(x));
    parse(parser, varargin{:});
    options = parser.Results;

    info = imfinfo(tifPath);
    nFrames = numel(info);
    if nFrames < 2
        error('The TIFF stack must contain at least two frames.');
    end

    [rowRange, columnRange] = roiRanges(info(1), options.ROI);
    if options.UseSingle
        intensity = zeros(nFrames, 1, 'single');
    else
        intensity = zeros(nFrames, 1);
    end

    for frameIndex = 1:nFrames
        frame = imread(tifPath, frameIndex, 'Info', info);
        if ndims(frame) == 3
            frame = rgb2gray(frame);
        end
        frame = frame(rowRange, columnRange);
        intensity(frameIndex) = mean(frame(:));
    end

    intensity = double(intensity);
    fluctuations = intensity - mean(intensity);
    variance = mean(fluctuations.^2);
    if variance <= 0
        error('The spatially averaged intensity has zero variance.');
    end

    maxLag = options.MaxLag;
    if isempty(maxLag)
        maxLag = nFrames - 1;
    else
        maxLag = min(floor(maxLag), nFrames - 1);
    end

    correlation = zeros(maxLag + 1, 1);
    correlation(1) = 1;
    for lag = 1:maxLag
        correlation(lag + 1) = mean(fluctuations(1:nFrames-lag) .* ...
            fluctuations(1+lag:nFrames)) / variance;
    end

    lags = (0:maxLag).';
    result = struct('intensity', intensity, ...
        'fluctuations', fluctuations, 'correlation', correlation, ...
        'lags', lags, 'time', lags * options.FrameTime, ...
        'variance', variance, 'roi', options.ROI);

    if options.MakePlot
        figure('Color', 'w');
        plot(result.time, result.correlation, 'o-', 'LineWidth', 1.5);
        box on;
        xlabel('Lag time (s)');
        ylabel('C(\tau)');
        title('Global intensity autocorrelation');
        ylim([-1, 1.05]);
    end
end

function [rowRange, columnRange] = roiRanges(info, roi)
    if isempty(roi)
        rowRange = 1:info.Height;
        columnRange = 1:info.Width;
        return;
    end
    x1 = floor(roi(1));
    y1 = floor(roi(2));
    x2 = x1 + floor(roi(3)) - 1;
    y2 = y1 + floor(roi(4)) - 1;
    if x1 < 1 || y1 < 1 || x2 > info.Width || y2 > info.Height
        error('ROI lies outside the TIFF image.');
    end
    rowRange = y1:y2;
    columnRange = x1:x2;
end
