function result = pixel_temporal_autocorrelation(tifPath, varargin)
% Copyright (c) 2026 Zachary Gao Sun. All rights reserved.
% Repository: actomyosin-calorimetry-nonmonotonic-dissipation-project
%PIXEL_TEMPORAL_AUTOCORRELATION Per-pixel TIFF autocorrelation.
%   RESULT = PIXEL_TEMPORAL_AUTOCORRELATION(TIFPATH) detrends each pixel
%   by its temporal mean and computes its normalized temporal correlation.
%   The caller supplies the data path at runtime.
%
%   Name-value options:
%       'MaxLag'     largest lag in frames (default: all lags)
%       'FrameTime'  seconds per frame (default 1)
%       'ROI'        [xmin ymin width height] or [] (default [])
%       'UseSingle'  store image stack as single (default true)
%       'VarianceEpsilon' threshold for valid pixels (default 1e-12)
%       'MakePlot'   plot spatially averaged result (default false)

    parser = inputParser;
    addParameter(parser, 'MaxLag', [], ...
        @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x >= 0));
    addParameter(parser, 'FrameTime', 1, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(parser, 'ROI', [], ...
        @(x) isempty(x) || (isnumeric(x) && numel(x) == 4));
    addParameter(parser, 'UseSingle', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'VarianceEpsilon', 1e-12, ...
        @(x) isnumeric(x) && isscalar(x) && x >= 0);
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
    height = numel(rowRange);
    width = numel(columnRange);

    if options.UseSingle
        stack = zeros(height, width, nFrames, 'single');
    else
        stack = zeros(height, width, nFrames);
    end
    for frameIndex = 1:nFrames
        frame = imread(tifPath, frameIndex, 'Info', info);
        if ndims(frame) == 3
            frame = rgb2gray(frame);
        end
        frame = frame(rowRange, columnRange);
        stack(:, :, frameIndex) = cast(frame, 'like', stack);
    end

    maxLag = options.MaxLag;
    if isempty(maxLag)
        maxLag = nFrames - 1;
    else
        maxLag = min(floor(maxLag), nFrames - 1);
    end

    temporalMean = mean(stack, 3);
    fluctuations = stack - temporalMean;
    temporalVariance = mean(fluctuations.^2, 3);
    validPixels = temporalVariance > options.VarianceEpsilon;
    if ~any(validPixels, 'all')
        error('No pixels exceed the temporal variance threshold.');
    end

    correlationMap = zeros(height, width, maxLag + 1, 'like', stack);
    zeroLag = zeros(height, width, 'like', stack);
    zeroLag(validPixels) = 1;
    correlationMap(:, :, 1) = zeroLag;
    meanCorrelation = zeros(maxLag + 1, 1);
    meanCorrelation(1) = 1;

    for lag = 1:maxLag
        numerator = mean(fluctuations(:, :, 1:nFrames-lag) .* ...
            fluctuations(:, :, 1+lag:nFrames), 3);
        frameCorrelation = zeros(height, width, 'like', stack);
        frameCorrelation(validPixels) = numerator(validPixels) ./ ...
            temporalVariance(validPixels);
        correlationMap(:, :, lag + 1) = frameCorrelation;
        meanCorrelation(lag + 1) = mean(frameCorrelation(validPixels));
    end

    lags = (0:maxLag).';
    result = struct('correlationMap', correlationMap, ...
        'meanCorrelation', meanCorrelation, 'lags', lags, ...
        'time', lags * options.FrameTime, 'validPixels', validPixels, ...
        'temporalMean', temporalMean, ...
        'temporalVariance', temporalVariance, 'roi', options.ROI);

    if options.MakePlot
        figure('Color', 'w');
        plot(result.time, result.meanCorrelation, 'o-', 'LineWidth', 1.5);
        box on;
        xlabel('Lag time (s)');
        ylabel('C(\tau)');
        title('Spatially averaged pixel autocorrelation');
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
