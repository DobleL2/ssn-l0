function [LAP, M, coords_i, interior, coords, tris, boundary] = fem_matrices_unit_square_P1(n)
%FEM_MATRICES_UNIT_SQUARE_P1
% Construye matrices FEM P1 para -lap en [0,1]^2 con y=0 en frontera.
% Elige N = n+1 para que #DOF interiores = n^2.
%
% Outputs:
%   LAP      : K_ii (rigidez interior)  (m x m)
%   M        : M_ii (masa interior)     (m x m)
%   coords_i : coords de nodos interiores (m x 2)
%   interior : indices globales de nodos interiores
%   coords, tris, boundary : malla completa

    N = n + 1; % clave: (N-1)^2 = n^2
    [coords, tris, boundary] = mesh_unit_square(N);

    [Kfull, Mfull] = assemble_KM_P1(coords, tris);

    interior = find(~boundary);
    coords_i = coords(interior,:);

    LAP = Kfull(interior, interior);
    M   = Mfull(interior, interior);
end


function [K, M] = assemble_KM_P1(coords, tris)
% Ensambla K y M globales (sin imponer Dirichlet).

    nNodes = size(coords,1);
    nTris  = size(tris,1);

    % Prealocar COO: 9 entradas por triángulo
    I = zeros(9*nTris,1);
    J = zeros(9*nTris,1);
    VK = zeros(9*nTris,1);
    VM = zeros(9*nTris,1);

    idx = 0;

    for t = 1:nTris
        nodes = tris(t,:);
        xy = coords(nodes,:);

        [Ke, Area] = local_stiffness_P1(xy);
        Me = local_mass_P1(Area);

        for a = 1:3
            for b = 1:3
                idx = idx + 1;
                I(idx)  = nodes(a);
                J(idx)  = nodes(b);
                VK(idx) = Ke(a,b);
                VM(idx) = Me(a,b);
            end
        end
    end

    K = sparse(I, J, VK, nNodes, nNodes);
    M = sparse(I, J, VM, nNodes, nNodes);
end


function [Ke, Area] = local_stiffness_P1(xy)
% Rigidez local P1 en triángulo.

    x1 = xy(1,1); y1 = xy(1,2);
    x2 = xy(2,1); y2 = xy(2,2);
    x3 = xy(3,1); y3 = xy(3,2);

    detJ = (x2-x1)*(y3-y1) - (x3-x1)*(y2-y1);
    Area = 0.5 * abs(detJ);
    if Area <= 0, error('Triangulo degenerado.'); end

    b = [y2-y3; y3-y1; y1-y2];
    c = [x3-x2; x1-x3; x2-x1];

    Ke = (b*b.' + c*c.') / (4*Area);
end


function Me = local_mass_P1(Area)
% Masa local consistente P1:
% Me = (Area/12) * [2 1 1; 1 2 1; 1 1 2]

    Me = (Area/12) * [2 1 1; 1 2 1; 1 1 2];
end
