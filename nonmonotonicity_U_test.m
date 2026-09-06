function [analysisResults, datasets] = nonmonotonicity_U_test(datasetSpecs, varargin)
% Copyright (c) 2026 Zachary Gao Sun. All rights reserved.
% Repository: actomyosin-calorimetry-nonmonotonic-dissipation-project
%NONMONOTONICITY_U_TEST Test replicate data for a one-peak response.
%   [RESULTS, DATASETS] = NONMONOTONICITY_U_TEST(SPECS) compares the best
%   nondecreasing and nonincreasing fits with a one-mode, shape-constrained
%   fit. It also performs a quadratic inverse-U sensitivity analysis on
%   log10 concentration. No experimental measurements are stored here.
%
%   SPECS is a struct array. Each element must contain:
%       name, panelLabel, Rrows, responseRows, color, marker,
%       yLabel, xLimits, yLimits, yTicks
%   Rrows is one positive concentration per row. responseRows is a cell
%   array containing the replicate measurements for the corresponding row.
%
%   Name-value options:
%       'Alpha'        significance level (default 0.05)
%       'NBootstrap'   bootstrap iterations (default 10000)
%       'RandomSeed'   reproducible base seed (default 1)
%       'MakePlots'    create manuscript-style figures (default true)
%
%   The overall shape-constrained p-value is the larger of the bootstrap
%   p-values against the two monotonic directions; both directions must be
%   rejected to conclude nonmonotonicity.

    parser = inputParser;
    addParameter(parser, 'Alpha', 0.05, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
    addParameter(parser, 'NBootstrap', 10000, ...
        @(x) isnumeric(x) && isscalar(x) && x >= 1 && mod(x, 1) == 0);
    addParameter(parser, 'RandomSeed', 1, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x));
    addParameter(parser, 'MakePlots', true, ...
        @(x) islogical(x) && isscalar(x));
    parse(parser, varargin{:});

    alpha = parser.Results.Alpha;
    nBootstrap = parser.Results.NBootstrap;
    randomSeed = parser.Results.RandomSeed;
    makePlots = parser.Results.MakePlots;

    if isempty(datasetSpecs) || ~isstruct(datasetSpecs)
        error('datasetSpecs must be a nonempty struct array.');
    end
    requiredFields = {'name', 'panelLabel', 'Rrows', 'responseRows', ...
        'color', 'marker', 'yLabel', 'xLimits', 'yLimits', 'yTicks'};
    missingFields = setdiff(requiredFields, fieldnames(datasetSpecs));
    if ~isempty(missingFields)
        error('datasetSpecs is missing fields: %s', ...
            strjoin(missingFields, ', '));
    end

    datasetCells = cell(size(datasetSpecs));
    for datasetIndex = 1:numel(datasetSpecs)
        spec = datasetSpecs(datasetIndex);
        datasetCells{datasetIndex} = prepareDataset(...
            spec.name, spec.panelLabel, spec.Rrows, spec.responseRows, ...
            spec.color, spec.marker, spec.yLabel, spec.xLimits, ...
            spec.yLimits, spec.yTicks);
    end
    datasets = [datasetCells{:}];

    analysisResultsCell = cell(size(datasets));
    for datasetIndex = 1:numel(datasets)
        datasetSeed = randomSeed + datasetIndex - 1;
        analysisResultsCell{datasetIndex} = runFullRangeAnalysis(...
            datasets(datasetIndex), alpha, nBootstrap, datasetSeed);
        printAnalysisResults(datasets(datasetIndex), ...
            analysisResultsCell{datasetIndex}, alpha, nBootstrap, datasetSeed);
    end
    analysisResults = [analysisResultsCell{:}];

    if makePlots
        panelLabels = {datasets.panelLabel};
        uniquePanels = unique(panelLabels, 'stable');
        for panelIndex = 1:numel(uniquePanels)
            selected = strcmp(panelLabels, uniquePanels{panelIndex});
            plotAnalysisFigure(datasets(selected), analysisResults(selected), ...
                alpha, sprintf('%s: full-range nonmonotonicity tests', ...
                uniquePanels{panelIndex}));
        end
    end
end

%% Local function: assemble long-form observations and dose summaries
function data = prepareDataset(name, panelLabel, Rrows, responseRows, ...
        color, marker, yLabel, xLimits, yLimits, yTicks)
    Rrows = Rrows(:);
    if numel(Rrows) ~= numel(responseRows)
        error('%s: R_myo rows and response rows must have equal length.', name);
    end

    x = zeros(0, 1);
    y = zeros(0, 1);
    for rowIndex = 1:numel(Rrows)
        rowValues = responseRows{rowIndex}(:);
        rowValues = rowValues(isfinite(rowValues));
        if isempty(rowValues)
            continue;
        end
        if ~isfinite(Rrows(rowIndex)) || Rrows(rowIndex) <= 0
            error('%s: every analyzed R_myo value must be finite and positive.', name);
        end
        x = [x; repmat(Rrows(rowIndex), numel(rowValues), 1)]; %#ok<AGROW>
        y = [y; rowValues]; %#ok<AGROW>
    end

    [R, ~, groupIndex] = unique(x, 'sorted');
    nPerDose = accumarray(groupIndex, 1);
    groupMeans = accumarray(groupIndex, y, [], @mean);
    groupSD = accumarray(groupIndex, y, [], @std);
    fittedGroupMean = groupMeans(groupIndex);
    SSEpure = sum((y - fittedGroupMean).^2);
    dfPure = numel(y) - numel(R);
    if dfPure <= 0
        error('%s: replicate measurements are required to estimate pure error.', name);
    end

    data = struct(...
        'name', name, ...
        'panelLabel', panelLabel, ...
        'R', R, ...
        'x', x, ...
        'y', y, ...
        'nPerDose', nPerDose, ...
        'groupMeans', groupMeans, ...
        'groupSD', groupSD, ...
        'weights', nPerDose, ...
        'SSEpure', SSEpure, ...
        'dfPure', dfPure, ...
        'sigmaPure', sqrt(SSEpure / dfPure), ...
        'color', color, ...
        'marker', marker, ...
        'yLabel', yLabel, ...
        'xLimits', xLimits, ...
        'yLimits', yLimits, ...
        'yTicks', yTicks);
end

%% Local function: primary shape test and quadratic sensitivity test
function result = runFullRangeAnalysis(data, alpha, nBootstrap, randomSeed)
    nDose = numel(data.R);

    [muIncreasing, SSEIncreasing] = constrainedMeanFit(...
        data.groupMeans, data.weights, "increasing");
    [muDecreasing, SSEDecreasing] = constrainedMeanFit(...
        data.groupMeans, data.weights, "decreasing");
    [muUnimodal, SSEUnimodal] = constrainedMeanFit(...
        data.groupMeans, data.weights, "unimodal");

    TIncreasing = max(0, SSEIncreasing - SSEUnimodal);
    TDecreasing = max(0, SSEDecreasing - SSEUnimodal);

    % Parametric bootstrap under each fitted monotonic null. Simulating
    % group means with SD sigma/sqrt(n_i) is equivalent to simulating all
    % Gaussian replicates and then averaging, and it permits unequal n_i.
    rng(randomSeed, 'twister');
    TIncreasingBootstrap = zeros(nBootstrap, 1);
    TDecreasingBootstrap = zeros(nBootstrap, 1);
    groupMeanSE = data.sigmaPure ./ sqrt(data.nPerDose);

    for bootstrapIndex = 1:nBootstrap
        meanBootIncreasing = muIncreasing + ...
            groupMeanSE .* randn(nDose, 1);
        [~, SSEIncBoot] = constrainedMeanFit(...
            meanBootIncreasing, data.weights, "increasing");
        [~, SSEUniFromIncBoot] = constrainedMeanFit(...
            meanBootIncreasing, data.weights, "unimodal");
        TIncreasingBootstrap(bootstrapIndex) = ...
            max(0, SSEIncBoot - SSEUniFromIncBoot);

        meanBootDecreasing = muDecreasing + ...
            groupMeanSE .* randn(nDose, 1);
        [~, SSEDecBoot] = constrainedMeanFit(...
            meanBootDecreasing, data.weights, "decreasing");
        [~, SSEUniFromDecBoot] = constrainedMeanFit(...
            meanBootDecreasing, data.weights, "unimodal");
        TDecreasingBootstrap(bootstrapIndex) = ...
            max(0, SSEDecBoot - SSEUniFromDecBoot);
    end

    pVsIncreasing = (1 + sum(TIncreasingBootstrap >= ...
        TIncreasing - 1e-12)) / (nBootstrap + 1);
    pVsDecreasing = (1 + sum(TDecreasingBootstrap >= ...
        TDecreasing - 1e-12)) / (nBootstrap + 1);
    pShapeConstrained = max(pVsIncreasing, pVsDecreasing);

    peakTolerance = 1e-10 * max(1, max(abs(muUnimodal)));
    peakIndices = find(abs(muUnimodal - max(muUnimodal)) <= peakTolerance);
    peakIsInternal = min(peakIndices) > 1 && max(peakIndices) < nDose;
    hasRiseAndFall = peakIsInternal && ...
        muUnimodal(1) < max(muUnimodal) - peakTolerance && ...
        muUnimodal(end) < max(muUnimodal) - peakTolerance;
    rejectMonotonicity = pShapeConstrained < alpha && hasRiseAndFall;

    if SSEIncreasing <= SSEDecreasing
        muBestMonotonic = muIncreasing;
        bestMonotonicDirection = 'nondecreasing';
    else
        muBestMonotonic = muDecreasing;
        bestMonotonicDirection = 'nonincreasing';
    end

    % Full-range quadratic inverse-U sensitivity analysis.
    z = log10(data.x);
    X = [ones(size(z)), z, z.^2];
    beta = X \ data.y;
    yHat = X * beta;
    residual = data.y - yHat;
    n = numel(data.y);
    pQuadratic = rank(X);
    dfError = n - pQuadratic;
    SSEQuadratic = residual.' * residual;
    MSEQuadratic = SSEQuadratic / dfError;
    covBeta = MSEQuadratic * ((X.' * X) \ eye(size(X, 2)));

    zLow = min(z);
    zHigh = max(z);
    cLow = [0, 1, 2*zLow];
    cHigh = [0, 1, 2*zHigh];
    slopeLow = cLow * beta;
    slopeHigh = cHigh * beta;
    seSlopeLow = sqrt(cLow * covBeta * cLow.');
    seSlopeHigh = sqrt(cHigh * covBeta * cHigh.');
    tLow = slopeLow / seSlopeLow;
    tHigh = slopeHigh / seSlopeHigh;
    pLow = 1 - tcdf(tLow, dfError);
    pHigh = tcdf(tHigh, dfError);
    pInverseU = max(pLow, pHigh);

    zQuadraticPeak = -beta(2) / (2 * beta(3));
    RmyoQuadraticPeak = 10.^zQuadraticPeak;
    quadraticPeakInside = isfinite(zQuadraticPeak) && ...
        zQuadraticPeak > zLow && zQuadraticPeak < zHigh;
    quadraticConcaveDown = beta(3) < 0;
    rejectQuadraticInverseU = pInverseU < alpha && ...
        quadraticPeakInside && quadraticConcaveDown;

    SSElackOfFit = max(0, SSEQuadratic - data.SSEpure);
    dfLackOfFit = nDose - pQuadratic;
    if dfLackOfFit > 0
        FlackOfFit = (SSElackOfFit / dfLackOfFit) / ...
            (data.SSEpure / data.dfPure);
        pLackOfFit = 1 - fcdf(FlackOfFit, dfLackOfFit, data.dfPure);
    else
        FlackOfFit = NaN;
        pLackOfFit = NaN;
    end

    result = struct(...
        'muIncreasing', muIncreasing, ...
        'muDecreasing', muDecreasing, ...
        'muUnimodal', muUnimodal, ...
        'muBestMonotonic', muBestMonotonic, ...
        'bestMonotonicDirection', bestMonotonicDirection, ...
        'SSEIncreasing', SSEIncreasing, ...
        'SSEDecreasing', SSEDecreasing, ...
        'SSEUnimodal', SSEUnimodal, ...
        'TIncreasing', TIncreasing, ...
        'TDecreasing', TDecreasing, ...
        'pVsIncreasing', pVsIncreasing, ...
        'pVsDecreasing', pVsDecreasing, ...
        'pShapeConstrained', pShapeConstrained, ...
        'hasRiseAndFall', hasRiseAndFall, ...
        'rejectMonotonicity', rejectMonotonicity, ...
        'peakRLow', data.R(min(peakIndices)), ...
        'peakRHigh', data.R(max(peakIndices)), ...
        'peakFittedMean', max(muUnimodal), ...
        'beta', beta, ...
        'covBeta', covBeta, ...
        'dfError', dfError, ...
        'zLow', zLow, ...
        'zHigh', zHigh, ...
        'slopeLow', slopeLow, ...
        'slopeHigh', slopeHigh, ...
        'pLow', pLow, ...
        'pHigh', pHigh, ...
        'pInverseU', pInverseU, ...
        'RmyoQuadraticPeak', RmyoQuadraticPeak, ...
        'quadraticPeakInside', quadraticPeakInside, ...
        'quadraticConcaveDown', quadraticConcaveDown, ...
        'rejectQuadraticInverseU', rejectQuadraticInverseU, ...
        'dfLackOfFit', dfLackOfFit, ...
        'FlackOfFit', FlackOfFit, ...
        'pLackOfFit', pLackOfFit);
end

%% Local function: print a complete result block for one condition
function printAnalysisResults(data, result, alpha, nBootstrap, randomSeed)
    fprintf('\n============================================================\n');
    fprintf('%s: TEST OF NONMONOTONICITY\n', upper(data.name));
    fprintf('============================================================\n');
    fprintf('N = %d observations across %d unique concentrations\n', ...
        numel(data.y), numel(data.R));
    fprintf('Replicates by increasing concentration: %s\n', ...
        mat2str(data.nPerDose.'));
    fprintf('Bootstrap iterations = %d; random seed = %d\n', ...
        nBootstrap, randomSeed);
    fprintf('Pooled within-dose SD = %.8g\n\n', data.sigmaPure);

    fprintf('1. PRIMARY SHAPE-CONSTRAINED TEST (NO SYMMETRY ASSUMPTION)\n');
    fprintf(['Improvement over best nondecreasing fit = %.8g; ', ...
        'bootstrap p = %.6g\n'], result.TIncreasing, result.pVsIncreasing);
    fprintf(['Improvement over best nonincreasing fit = %.8g; ', ...
        'bootstrap p = %.6g\n'], result.TDecreasing, result.pVsDecreasing);
    fprintf(['Overall monotonic-versus-unimodal p = ', ...
        'max(component p values) = %.6g\n'], result.pShapeConstrained);
    fprintf('Best monotonic direction = %s\n', ...
        result.bestMonotonicDirection);
    fprintf('Best unimodal fit has an internal rise and fall: %s\n', ...
        string(result.hasRiseAndFall));
    fprintf('Reject monotonicity at alpha = %.3f: %s\n', ...
        alpha, string(result.rejectMonotonicity));
    if result.peakRLow == result.peakRHigh
        fprintf('Descriptive sampled peak: Rmyo = %.8g; fitted mean = %.8g\n\n', ...
            result.peakRLow, result.peakFittedMean);
    else
        fprintf(['Descriptive fitted peak plateau: Rmyo = %.8g to %.8g; ', ...
            'fitted mean = %.8g\n\n'], result.peakRLow, ...
            result.peakRHigh, result.peakFittedMean);
    end

    fprintf('2. QUADRATIC INVERSE-U SENSITIVITY ANALYSIS\n');
    fprintf('Low-end slope = %.8g; one-sided p = %.6g\n', ...
        result.slopeLow, result.pLow);
    fprintf('High-end slope = %.8g; one-sided p = %.6g\n', ...
        result.slopeHigh, result.pHigh);
    fprintf('Quadratic inverse-U p = %.6g; reject = %s\n', ...
        result.pInverseU, string(result.rejectQuadraticInverseU));
    fprintf('Quadratic-model peak Rmyo = %.8g (model-dependent)\n', ...
        result.RmyoQuadraticPeak);
    if result.dfLackOfFit > 0
        fprintf('Quadratic lack-of-fit F(%d,%d) = %.4f; p = %.6g\n', ...
            result.dfLackOfFit, data.dfPure, ...
            result.FlackOfFit, result.pLackOfFit);
    else
        fprintf('Quadratic lack-of-fit test unavailable (no lack-of-fit df).\n');
    end

    if result.rejectMonotonicity
        fprintf(['Interpretation: both monotonic directions are rejected; ', ...
            'the primary test supports a one-peak response.\n']);
    else
        fprintf(['Interpretation: not all monotonic explanations are rejected; ', ...
            'report a nonmonotonic pattern rather than proof.\n']);
    end
end

%% Local function: plot primary and sensitivity analyses
function plotAnalysisFigure(dataArray, resultArray, alpha, figureTitle)
    figure('Color', 'w', 'Position', [100, 100, 1020, 500], ...
        'Name', figureTitle);
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile;
    hold on;
    primaryHandles = gobjects(0);
    primaryLabels = strings(0);
    for conditionIndex = 1:numel(dataArray)
        data = dataArray(conditionIndex);
        result = resultArray(conditionIndex);
        lightColor = lightenColor(data.color, 0.62);
        displayName = legendConditionName(data.name);

        plot(data.x, data.y, 'LineStyle', 'none', ...
            'Marker', data.marker, 'MarkerSize', 5.0, ...
            'MarkerFaceColor', lightColor, 'MarkerEdgeColor', lightColor, ...
            'HandleVisibility', 'off');
        hUnimodal = plot(data.R, result.muUnimodal, '--', ...
            'Color', data.color, 'LineWidth', 1.6);
        hMonotonic = plot(data.R, result.muBestMonotonic, ':', ...
            'Color', data.color, 'LineWidth', 1.5);
        hMean = errorbar(data.R, data.groupMeans, data.groupSD, ...
            'LineStyle', 'none', 'Marker', data.marker, ...
            'Color', data.color, 'MarkerFaceColor', data.color, ...
            'MarkerEdgeColor', data.color, 'MarkerSize', 6.0, ...
            'LineWidth', 1.0, 'CapSize', 6);

        primaryHandles = [primaryHandles, hMean, hUnimodal, hMonotonic]; %#ok<AGROW>
        primaryLabels = [primaryLabels, ...
            sprintf('%s: mean +/- SD', displayName), ...
            sprintf('%s: unimodal fit (p = %.3g)', ...
                displayName, result.pShapeConstrained), ...
            sprintf('%s: best monotonic fit (%s)', ...
                displayName, result.bestMonotonicDirection)]; %#ok<AGROW>
    end
    styleAxes(dataArray(1));
    text(-0.12, 1.04, 'a', 'Units', 'normalized', ...
        'FontName', 'Arial', 'FontSize', 13, 'FontWeight', 'bold');
    legendPrimary = legend(primaryHandles, cellstr(primaryLabels), ...
        'Location', chooseLegendLocation(numel(dataArray)));
    styleLegend(legendPrimary, numel(dataArray));
    title('Shape-constrained analysis', 'FontWeight', 'normal');

    nexttile;
    hold on;
    quadraticHandles = gobjects(0);
    quadraticLabels = strings(0);
    for conditionIndex = 1:numel(dataArray)
        data = dataArray(conditionIndex);
        result = resultArray(conditionIndex);
        lightColor = lightenColor(data.color, 0.62);
        displayName = legendConditionName(data.name);
        zGrid = linspace(result.zLow, result.zHigh, 400).';
        xGrid = 10.^zGrid;
        XGrid = [ones(size(zGrid)), zGrid, zGrid.^2];
        yGrid = XGrid * result.beta;
        seMeanGrid = sqrt(sum((XGrid * result.covBeta) .* XGrid, 2));
        tCritical = tinv(1 - alpha / 2, result.dfError);
        ciLower = yGrid - tCritical * seMeanGrid;
        ciUpper = yGrid + tCritical * seMeanGrid;

        hCI = fill([xGrid; flipud(xGrid)], ...
            [ciLower; flipud(ciUpper)], lightColor, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.32);
        hQuadratic = plot(xGrid, yGrid, '--', ...
            'Color', data.color, 'LineWidth', 1.6);
        plot(data.x, data.y, 'LineStyle', 'none', ...
            'Marker', data.marker, 'MarkerSize', 5.0, ...
            'MarkerFaceColor', lightColor, 'MarkerEdgeColor', lightColor, ...
            'HandleVisibility', 'off');
        hMean = errorbar(data.R, data.groupMeans, data.groupSD, ...
            'LineStyle', 'none', 'Marker', data.marker, ...
            'Color', data.color, 'MarkerFaceColor', data.color, ...
            'MarkerEdgeColor', data.color, 'MarkerSize', 6.0, ...
            'LineWidth', 1.0, 'CapSize', 6);

        quadraticHandles = [quadraticHandles, hMean, hQuadratic, hCI]; %#ok<AGROW>
        quadraticLabels = [quadraticLabels, ...
            sprintf('%s: mean +/- SD', displayName), ...
            sprintf('%s: quadratic fit (p = %.3g)', ...
                displayName, result.pInverseU), ...
            sprintf('%s: 95%% pointwise CI', displayName)]; %#ok<AGROW>
    end
    styleAxes(dataArray(1));
    text(-0.12, 1.04, 'b', 'Units', 'normalized', ...
        'FontName', 'Arial', 'FontSize', 13, 'FontWeight', 'bold');
    legendQuadratic = legend(quadraticHandles, cellstr(quadraticLabels), ...
        'Location', chooseLegendLocation(numel(dataArray)));
    styleLegend(legendQuadratic, numel(dataArray));
    title('Quadratic inverse-U sensitivity', 'FontWeight', 'normal');
end

%% Local function: manuscript-style axes
function styleAxes(data)
    set(gca, 'XScale', 'log', 'Box', 'on', 'FontName', 'Arial', ...
        'FontSize', 10, 'LineWidth', 0.8, 'TickDir', 'in', ...
        'TickLength', [0.018, 0.018], 'XMinorTick', 'on', ...
        'YMinorTick', 'on');
    axtoolbar(gca, {});
    xlabel('R_{myo}');
    ylabel(data.yLabel, 'Interpreter', 'latex');
    xlim(data.xLimits);
    ylim(data.yLimits);
    yticks(data.yTicks);
    axis square;
    grid off;
end

%% Local function: compact, borderless manuscript legend
function styleLegend(legendHandle, nConditions)
    legendHandle.Box = 'off';
    legendHandle.FontName = 'Arial';
    if nConditions > 1
        legendHandle.FontSize = 6.8;
    else
        legendHandle.FontSize = 8;
    end
end

%% Local function: keep multi-condition legends in the empty low-x region
function location = chooseLegendLocation(nConditions)
    if nConditions > 1
        location = 'northwest';
    else
        location = 'northeast';
    end
end

%% Local function: TeX legend spelling used in the manuscript
function displayName = legendConditionName(name)
    if strcmpi(name, 'alpha-actinin')
        displayName = '\alpha-actinin';
    else
        displayName = name;
    end
end

%% Local function: mix a manuscript color with white
function lightColor = lightenColor(color, whiteFraction)
    lightColor = (1 - whiteFraction) * color + whiteFraction * [1, 1, 1];
end

%% Local function: exact order-constrained weighted least-squares fit
function [bestFit, bestSSE] = constrainedMeanFit(observedMeans, weights, shape)
    observedMeans = observedMeans(:);
    weights = weights(:);
    k = numel(observedMeans);
    nPartitions = 2^(k - 1);
    bestSSE = Inf;
    bestFit = NaN(k, 1);
    tolerance = 1e-12;

    for partitionMask = 0:(nPartitions - 1)
        breakAfter = false(k - 1, 1);
        for edge = 1:(k - 1)
            breakAfter(edge) = bitget(partitionMask, edge) == 1;
        end

        blockEnds = [find(breakAfter); k];
        blockStarts = [1; blockEnds(1:end-1) + 1];
        nBlocks = numel(blockEnds);
        blockMeans = zeros(nBlocks, 1);
        fitted = zeros(k, 1);

        for block = 1:nBlocks
            indices = blockStarts(block):blockEnds(block);
            blockMeans(block) = sum(weights(indices) .* ...
                observedMeans(indices)) / sum(weights(indices));
            fitted(indices) = blockMeans(block);
        end

        switch lower(string(shape))
            case "increasing"
                feasible = all(diff(blockMeans) >= -tolerance);
            case "decreasing"
                feasible = all(diff(blockMeans) <= tolerance);
            case "unimodal"
                feasible = false;
                for modeBlock = 1:nBlocks
                    leftOK = all(diff(blockMeans(1:modeBlock)) >= -tolerance);
                    rightOK = all(diff(blockMeans(modeBlock:end)) <= tolerance);
                    if leftOK && rightOK
                        feasible = true;
                        break;
                    end
                end
            otherwise
                error('Unknown shape constraint: %s', shape);
        end

        if feasible
            candidateSSE = sum(weights .* (observedMeans - fitted).^2);
            if candidateSSE < bestSSE - tolerance
                bestSSE = candidateSSE;
                bestFit = fitted;
            end
        end
    end

    if ~isfinite(bestSSE)
        error('No feasible %s fit was found.', shape);
    end
end
