function [y, coords, tris, interior] = fem_poisson_unit_square(N, ufun)
%FEM_POISSON_UNIT_SQUARE  Resuelve -lap y = u con y=0 en [0,1]^2 usando FEM P1.
%
% Inputs:
%   N    : numero de subintervalos por lado (malla (N+1)x(N+1))
%   ufun : function handle @(x,y) u(x,y). Ej: @(x,y) 1 + 0*x
%
% Outputs:
%   y        : solucion nodal (nNodes x 1), incluye frontera (cero en frontera)
%   coords   : (nNodes x 2) coordenadas (x,y)
%   tris     : (nTris x 3) conectividad
%   interior : indices de nodos interiores

    if nargin < 2
        ufun = @(x,y) 1 + 0*x; % default u=1
    end

    % --- Malla
    [coords, tris, boundary] = mesh_unit_square(N);
    nNodes = size(coords,1);

    % --- Ensamble de K y F
    [K, F] = assemble_KF_P1(coords, tris, ufun);

    % --- Imponer Dirichlet homogéneo eliminando frontera
    interior = find(~boundary);
    Kii = K(interior, interior);
    Fi  = F(interior);

    % --- Resolver
    yi = Kii \ Fi;

    % --- Reconstruir solucion completa
    y = zeros(nNodes,1);
    y(interior) = yi;
end
