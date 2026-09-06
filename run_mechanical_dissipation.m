function out = run_mechanical_dissipation(vx_um, vy_um, px_um, ...
        window_px, overlap, dt, f_Hz, Gpp_Pa, varargin)
% Copyright (c) 2026 Zachary Gao Sun. All rights reserved.
% Repository: actomyosin-calorimetry-nonmonotonic-dissipation-project
%RUN_MECHANICAL_DISSIPATION Validate inputs and run spectral dissipation.
%   OUT = RUN_MECHANICAL_DISSIPATION(VX, VY, PX_UM, WINDOW_PX, OVERLAP,
%   DT, F_HZ, GPP_PA) accepts velocity and rheology data directly. It does
%   not load experiment-specific files or contain local filesystem paths.
%
%   Name-value options:
%       'Beta'      isotropy/tensor factor (default 2)
%       'Mask'      logical ROI in the output [ny,nx] layout (default [])
%       'MakePlot'  display the interior dissipation map (default false)

    parser = inputParser;
    addParameter(parser, 'Beta', 2, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'Mask', [], ...
        @(x) isempty(x) || islogical(x) || isnumeric(x));
    addParameter(parser, 'MakePlot', false, ...
        @(x) islogical(x) && isscalar(x));
    parse(parser, varargin{:});

    validateattributes(vx_um, {'numeric'}, {'real', 'nonempty', '3d'});
    validateattributes(vy_um, {'numeric'}, {'real', 'size', size(vx_um)});
    validateattributes(px_um, {'numeric'}, {'scalar', 'positive'});
    validateattributes(window_px, {'numeric'}, {'scalar', 'positive'});
    validateattributes(overlap, {'numeric'}, {'scalar', '>=', 0, '<', 1});
    validateattributes(dt, {'numeric'}, {'scalar', 'positive'});
    validateattributes(f_Hz, {'numeric'}, {'vector', 'positive'});
    validateattributes(Gpp_Pa, {'numeric'}, {'vector', 'nonnegative'});
    if numel(f_Hz) ~= numel(Gpp_Pa)
        error('f_Hz and Gpp_Pa must have the same number of elements.');
    end

    out = dissipation_2D_isotropic_spectral(vx_um, vy_um, px_um, ...
        window_px, overlap, dt, f_Hz, Gpp_Pa, parser.Results.Beta, ...
        parser.Results.Mask);

    if parser.Results.MakePlot
        map = out.p_map_Wm3;
        if all(size(map) > 2)
            map = map(2:end-1, 2:end-1);
        end
        figure('Color', 'w');
        imagesc(map);
        axis image tight;
        set(gca, 'YDir', 'normal');
        colorbar;
        title('Mechanical dissipation (W m^{-3})');
    end
end
