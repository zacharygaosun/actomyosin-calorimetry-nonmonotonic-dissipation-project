function [r_bins, C_r, C_map] = velocity_spatial_correlation(vx, vy, px_size)
% Copyright (c) 2026 Zachary Gao Sun. All rights reserved.
% Repository: actomyosin-calorimetry-nonmonotonic-dissipation-project
%VELOCITY_SPATIAL_CORRELATION
%   Compute spatial velocity correlation from PIV data.
%
%   Inputs
%   ------
%   vx, vy : [Nx, Ny, Nt] velocity components (x,y,t)
%   px_size (optional) : pixel size in physical units (e.g. microns/px).
%                        If provided, r_bins is returned in physical units.
%
%   Outputs
%   -------
%   r_bins : radial distances (pixels or physical units if px_size given)
%   C_r    : radially averaged correlation C(r) = <v(r0)·v(r0 + r)> / <|v|^2>
%   C_map  : 2D correlation map (fftshifted), normalized so C_map(0,0) ≈ 1

    if nargin < 3
        px_size = [];
    end

    % --- Basic sizes ---
    [Nx, Ny, Nt] = size(vx);

    % --- Accumulators for correlation and normalization ---
    accum_corr = zeros(Nx, Ny);
    accum_norm = 0;

    for k = 1:Nt
        vxk = vx(:,:,k);
        vyk = vy(:,:,k);

        % subtract spatial mean (optional but usually good)
        vxk = vxk - mean(vxk(:), 'omitnan');
        vyk = vyk - mean(vyk(:), 'omitnan');

        % handle NaNs (set to 0 so they don't blow up FFT)
        vxk(~isfinite(vxk)) = 0;
        vyk(~isfinite(vyk)) = 0;

        % --- FFT-based correlation (Wiener–Khinchin) ---
        Fvx = fft2(vxk);
        Fvy = fft2(vyk);

        % correlation of vector field: sum of component correlations
        corr_k = ifft2(abs(Fvx).^2 + abs(Fvy).^2);

        accum_corr = accum_corr + real(corr_k);

        % normalization: total <|v|^2> over space and time
        accum_norm = accum_norm + sum(vxk(:).^2 + vyk(:).^2);
    end

    % --- Normalize and center zero separation ---
    C_map = fftshift(accum_corr) / accum_norm;   % C(0,0) ≈ 1

    % --- Radial average to get C(r) ---
    % Build coordinate grid centered at zero
    [X, Y] = meshgrid( ...
        -floor(Ny/2):ceil(Ny/2)-1, ...
        -floor(Nx/2):ceil(Nx/2)-1);

    R = sqrt(X.^2 + Y.^2);

    r_max = floor(min(Nx, Ny) / 2);
    dr    = 1;  % bin size in pixels

    r_edges = 0:dr:r_max;
    r_bins  = 0.5 * (r_edges(1:end-1) + r_edges(2:end));

    C_r = nan(size(r_bins));

    for i = 1:numel(r_bins)
        mask = (R >= r_edges(i)) & (R < r_edges(i+1));
        vals = C_map(mask);
        if ~isempty(vals)
            C_r(i) = mean(vals, 'omitnan');
        end
    end

    % Convert to physical units if px_size given
    if ~isempty(px_size)
        r_bins = r_bins * px_size;
    end
end
