function [LAP, M, coords_i, interior, coords, tris, boundary] = build_FEM_operators(n)
%BUILD_FEM_OPERATORS Construye operadores FEM P1 en [0,1]^2 con Dirichlet 0.
% Elige N = n+1 para que #DOF interiores = (N-1)^2 = n^2.

    N = n + 1;
    [coords, tris, boundary] = mesh_unit_square(N);

    [Kfull, Mfull] = assemble_KM_P1(coords, tris);

    interior = find(~boundary);
    coords_i = coords(interior,:);

    LAP = Kfull(interior, interior);
    M   = Mfull(interior, interior);
end


function [K, M] = assemble_KM_P1(coords, tris)
    nNodes = size(coords,1);
    nTris  = size(tris,1);

    I = zeros(9*nTris,1);
    J = zeros(9*nTris,1);
    VK = zeros(9*nTris,1);
    VM = zeros(9*nTris,1);

    idx = 0;
    for t = 1:nTris
        nodes = tris(t,:);
        xy = coords(nodes,:);

        [Ke, Area] = local_stiffness_P1(xy);
        Me = (Area/12) * [2 1 1; 1 2 1; 1 1 2];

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
