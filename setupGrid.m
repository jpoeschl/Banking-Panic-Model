function [grd,states_no_run,states_run,funs,funs_run] = setupGrid(p,steady,opt)

grd = struct;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Options
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

scale_N_S_minus = 0.95;
scale_N_S_plus = 1.5;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Grid Bounds
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

grd.N_S_l = (1-scale_N_S_minus)*steady.N_S;
grd.N_S_u = (1+scale_N_S_plus)*steady.N_S;  % /////

p.uncondStd = sqrt(p.sigma_Z^2/(1-p.rho_Z^2));

if p.linear_Z == 0
    grd.Z_l = log(p.mu_Z) - 10*p.uncondStd;
    grd.Z_u = log(p.mu_Z) + 10*p.uncondStd;
else
    grd.Z_l = p.mu_Z - 10*p.uncondStd;
    grd.Z_u = p.mu_Z + 10*p.uncondStd;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% No Run Grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
funs = struct;
funs.orig_min = [grd.N_S_l grd.Z_l];
funs.orig_max = [grd.N_S_u grd.Z_u];

funs.unit_min = -ones(size(funs.orig_min));
funs.unit_max = ones(size(funs.orig_max));

% 1 Smolyak approximation level
funs.approx_level = opt.approxLevel;
funs.max_approx_level = max(funs.approx_level);
funs.nDims = length(funs.approx_level);

% 2 isotropic elements
elem_iso = Smolyak_Elem_Isotrop(funs.nDims,funs.max_approx_level);

% 3 anisotropic elements
elem_aniso = Smolyak_Elem_Anisotrop(elem_iso,funs.approx_level);
funs.elem = elem_aniso;

% 4 unit smolyak grid
unit_grid = Smolyak_Grid(funs.nDims,funs.max_approx_level,elem_aniso);

% 5 unit smolyak polynomials
funs.base_poly = Smolyak_Polynomial(unit_grid,funs.nDims,funs.max_approx_level,elem_aniso);

% original smolyak grid
states_no_run = Rescale(unit_grid,funs.orig_min,funs.orig_max,funs.unit_min,funs.unit_max);
grd.n_total = size(states_no_run,1);

grd.n_Z = 151;
grd.n_Xi = 1;
grd.scale = 10;

if grd.n_Xi == 1
    grd.eps_Xi = 0;
    grd.Xi_prob = 1;
else
    [grd.eps_Xi,grd.Xi_prob] = qnwnorm(grd.n_Xi,0,1);
end
% [grd.eps_Z,grd.Z_prob] = qnwnorm(grd.n_Z,0,1);
[grd.eps_Z,grd.Z_prob] = markov_wn(0,1,grd.scale,grd.n_Z);

zeroZ   = (grd.n_Z + 1)/2;
zeroXi  = (grd.n_Xi + 1)/2;
grd.zeroPos = (zeroXi-1)*grd.n_Z + zeroZ;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Run Grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
funs_run = struct;

funs_run.unit_min = funs.unit_min([2]);
funs_run.unit_max = funs.unit_max([2]);
funs_run.orig_min = funs.orig_min([2]);
funs_run.orig_max = funs.orig_max([2]);

% 1 Smolyak approximation level
funs_run.approx_level = funs.approx_level([2]);
funs_run.max_approx_level = max(funs_run.approx_level);
funs_run.nDims = length(funs_run.approx_level);

% 2 isotropic elements
elem_iso = Smolyak_Elem_Isotrop(funs_run.nDims,funs_run.max_approx_level);

% 3 anisotropic elements
elem_aniso = Smolyak_Elem_Anisotrop(elem_iso,funs_run.approx_level);
funs_run.elem = elem_aniso;

% 4 unit smolyak grid
unit_grid = Smolyak_Grid(funs_run.nDims,funs_run.max_approx_level,elem_aniso);

% 5 unit smolyak polynomials
funs_run.base_poly = Smolyak_Polynomial(unit_grid, ...
    funs_run.nDims,funs_run.max_approx_level,elem_aniso);

% original smolyak grid
states_run = Rescale(unit_grid,funs_run.orig_min, ...
    funs_run.orig_max,funs_run.unit_min,funs_run.unit_max);
grd.n_total_run = size(states_run,1);