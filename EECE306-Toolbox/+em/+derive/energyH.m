function W = energyH(G,A,mur)
%ENERGYH Magnetic energy per unit depth (J/m) on a Lab 7 grid.
%   W=EM.DERIVE.ENERGYH(G,A,MUR) integrates A.^2/(2*mu0*mur). A is
%   the NyxNx magnitude of B in tesla. MUR is positive scalar or NyxNx
%   relative permeability (default 1). Uses tensor trapezoidal weights.
if nargin<3 || isempty(mur), mur=1; end
if ~isstruct(G) || ~isscalar(G) || ~all(isfield(G,{'x','y'}))
    error('em:derive:energyH:Grid','G must be a grid2d struct.');
end
validateattributes(G.x,{'numeric'},{'vector','real','finite','increasing'},mfilename,'G.x');
validateattributes(G.y,{'numeric'},{'vector','real','finite','increasing'},mfilename,'G.y');
sz = [numel(G.y),numel(G.x)];
if any(sz<2), error('em:derive:energyH:Grid','G needs two nodes per axis.'); end
validateattributes(A,{'numeric'},{'size',sz,'real','finite','nonnegative'},mfilename,'A');
validateattributes(mur,{'numeric'},{'real','finite','positive'},mfilename,'mur');
if ~isscalar(mur) && ~isequal(size(mur),sz)
    error('em:derive:energyH:Permeability','mur must be scalar or NyxNx.');
end
W = trapz(G.y,trapz(G.x,double(A).^2./double(mur),2))/(2*em.const.mu0());
end
