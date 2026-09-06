function out = dissipation_2D_isotropic_spectral(vx_um, vy_um, px_um, window_px, overlap, dt, f_Hz, Gpp_Pa, beta, mask)
% Copyright (c) 2026 Zachary Gao Sun. All rights reserved.
% Repository: actomyosin-calorimetry-nonmonotonic-dissipation-project
% Dissipation from 2D velocity fields via D:D spectral method (per-volume, no boundary friction)
% Robust Welch settings + fixed indexing for masked pixel
%
% INPUTS
%   vx_um, vy_um  : [nx,ny,nt] velocities (µm/s) on the PIV GRID (one value per PIV vector)
%   px_um         : camera pixel size (µm/pixel)
%   window_px     : interrogation window size in pixels (e.g., 32)
%   overlap       : fractional overlap (e.g., 0.5)
%   dt            : frame interval (s)
%   f_Hz, Gpp_Pa  : rheology freq (Hz) and G'' (Pa), column vectors of equal length
%   beta          : isotropy/tensor factor (default 2.0)
%   mask          : optional logical [ny,nx] ROI in the permuted layout (see below)
%
% OUTPUT
%   out.p_mean_Wm3      : global mean volumetric power density (W/m^3)
%   out.p_map_Wm3       : [ny,nx] per-pixel map (W/m^3)
%   out.fPSD            : PSD frequency grid (Hz)
%   out.S2D_mean        : spatially averaged spectrum Sxx+Syy+2Sxy (s^-2/Hz)
%   out.eta_real        : eta'(2πf) (Pa·s)
%   out.dx_um, out.dy_um: inferred PIV vector spacings (µm)
%   out.details         : struct with Welch params etc.
%
if nargin < 9 || isempty(beta), beta = 2.0; end
if nargin < 10, mask = []; end

[nx,ny,nt] = size(vx_um);
if ~isequal(size(vy_um), [nx,ny,nt])
    error('vx_um and vy_um must be [nx,ny,nt].');
end

% PIV vector spacing (center-to-center) from window+overlap+pixel size
dx_um = window_px * (1 - overlap) * px_um;
dy_um = dx_um;

% Convert to meters & permute to [ny,nx,nt] for convenient indexing
dx = dx_um * 1e-6;  dy = dy_um * 1e-6;
vx = permute(vx_um,[2 1 3]) * 1e-6;   % m/s  -> [ny,nx,nt]
vy = permute(vy_um,[2 1 3]) * 1e-6;

[ny_,nx_,nt_] = size(vx);
assert(ny_==ny && nx_==nx && nt_==nt, 'Internal size mismatch after permute.');

% Mask
if isempty(mask)
    mask = true(ny,nx);
else
    if ~isequal(size(mask), [ny,nx])
        error('mask must be logical [ny,nx] in the permuted layout (match vx).');
    end
    mask = logical(mask);
end

% ---- Strain-rate tensor components ---------------------------------------
Dxx = zeros(ny,nx,nt); Dyy = Dxx; Dxy = Dxx;
for t = 1:nt
    vxt = vx(:,:,t);  vyt = vy(:,:,t);
    [dvx_dy, dvx_dx] = gradient(vxt, dy, dx);
    [dvy_dy, dvy_dx] = gradient(vyt, dy, dx);
    Dxx(:,:,t) = dvx_dx;
    Dyy(:,:,t) = dvy_dy;
    Dxy(:,:,t) = 0.5*(dvx_dy + dvy_dx);
end

% ---- Robust Welch parameters ---------------------------------------------
% choose seglen <= nt, power-of-two-ish, but not too small
if nt < 16
    seglen = nt;                 % very short series: just one segment
else
    seglen = 2^floor(log2(nt/4));
    seglen = min(nt, max(64, seglen));   % prefer >=64 without exceeding nt
end
nover   = max(0, floor(0.5*seglen - 1)); % strictly < seglen
nfft    = max(2^nextpow2(seglen), seglen);
win     = hann(seglen,'periodic');
Fs      = 1/dt;

% ---- Establish the common PSD frequency grid using a valid pixel ---------
[i0,j0] = find(mask, 1, 'first');
if isempty([i0,j0])
    error('Mask has no true pixels.');
end
ref_trace = squeeze(Dxx(i0,j0,:));
ref_trace = ref_trace - mean(ref_trace,'omitnan');
[~, fPSD] = pwelch(ref_trace, win, nover, nfft, Fs, 'onesided');

% Map rheology to fPSD
Gpp_on_f = interp1(f_Hz(:), Gpp_Pa(:), fPSD, 'linear', 0);   % Pa
eta_real = zeros(size(fPSD));                                % Pa·s
posf = fPSD > 0;
eta_real(posf) = Gpp_on_f(posf) ./ (2*pi*fPSD(posf));

% ---- Per-pixel PSDs & per-pixel dissipation map --------------------------
p_map   = nan(ny,nx);
Sxx_acc = 0; Syy_acc = 0; Sxy_acc = 0; npix = 0;

for i = 1:ny
    for j = 1:nx
        if ~mask(i,j), continue; end
        a_xx = double(squeeze(Dxx(i,j,:)));
        a_yy = double(squeeze(Dyy(i,j,:)));
        a_xy = double(squeeze(Dxy(i,j,:)));
        if any(isnan(a_xx)) || any(isnan(a_yy)) || any(isnan(a_xy)), continue; end

        a_xx = a_xx - mean(a_xx,'omitnan');
        a_yy = a_yy - mean(a_yy,'omitnan');
        a_xy = a_xy - mean(a_xy,'omitnan');

        [Pxx, fHz] = pwelch(a_xx, win, nover, nfft, Fs, 'onesided');
        [Pyy, ~  ] = pwelch(a_yy, win, nover, nfft, Fs, 'onesided');
        [Pxy, ~  ] = pwelch(a_xy, win, nover, nfft, Fs, 'onesided');

        % sanity: same frequency grid?
        if any(abs(fHz - fPSD) > max(1e-9, 1e-12*max(fPSD)))
            % if not, rebuild eta_real on this fHz and use it for this pixel only
            Gpp_loc  = interp1(f_Hz(:), Gpp_Pa(:), fHz, 'linear', 0);
            eta_loc  = zeros(size(fHz));
            pf       = fHz > 0;
            eta_loc(pf) = Gpp_loc(pf) ./ (2*pi*fHz(pf));
            S2D_pix  = max(Pxx + Pyy + 2*Pxy, 0);
            p_map(i,j) = 2 * beta * trapz(fHz, eta_loc .* S2D_pix);
        else
            S2D_pix  = max(Pxx + Pyy + 2*Pxy, 0);
            p_map(i,j) = 2 * beta * trapz(fPSD, eta_real .* S2D_pix);
        end

        Sxx_acc = Sxx_acc + Pxx;
        Syy_acc = Syy_acc + Pyy;
        Sxy_acc = Sxy_acc + Pxy;
        npix = npix + 1;
    end
end

% Spatially-averaged spectra
if npix > 0
    Sxx_mean = Sxx_acc / npix;
    Syy_mean = Syy_acc / npix;
    Sxy_mean = Sxy_acc / npix;
    S2D_mean = max(Sxx_mean + Syy_mean + 2*Sxy_mean, 0);
else
    S2D_mean = nan(size(fPSD));
end

% Global mean (averaging p_map over mask)
p_mean = mean(p_map(mask), 'omitnan');

% ---- Pack outputs ---------------------------------------------------------
out = struct();
out.p_mean_Wm3  = p_mean;
out.p_map_Wm3   = p_map;
out.fPSD        = fPSD(:);
out.S2D_mean    = S2D_mean(:);
out.eta_real    = eta_real(:);
out.dx_um       = dx_um;
out.dy_um       = dy_um;
out.beta        = beta;
out.details     = struct('seglen',seglen,'noverlap',nover,'nfft',nfft,'Fs',Fs, ...
                         'nt',nt,'mask_pixels',npix,'dt',dt,'overlap',overlap, ...
                         'window_px',window_px,'px_um',px_um);
end
