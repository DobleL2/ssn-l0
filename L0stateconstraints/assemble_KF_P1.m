function [K, F] = assemble_KF_P1(coords, tris, ufun)
%ASSEMBLE_KF_P1  Ensambla rigidez K y carga F para P1:
%   K_ij = ∫ grad(phi_i)·grad(phi_j)
%   F_i  = ∫ u phi_i
%
% Carga aproximada con u evaluada en baricentro:
%   F_e = (Area/3)*u(xc,yc)*[1;1;1]

    nNodes = size(coords,1);
    nTris  = size(tris,1);

    % prealocar COO (9 entradas por triangulo)
    I = zeros(9*nTris,1);
    J = zeros(9*nTris,1);
    V = zeros(9*nTris,1);
    F = zeros(nNodes,1);

    idx = 0;

    for t = 1:nTris
        nodes = tris(t,:);
        xy = coords(nodes, :);

        [Ke, Area] = local_stiffness_P1(xy);

        % carga local (baricentro)
        xc = mean(xy(:,1));
        yc = mean(xy(:,2));
        uval = ufun(xc, yc);
        Fe = (Area/3) * uval * ones(3,1);

        % ensamblar F
        F(nodes) = F(nodes) + Fe;

        % ensamblar K (COO)
        for a = 1:3
            for b = 1:3
                idx = idx + 1;
                I(idx) = nodes(a);
                J(idx) = nodes(b);
                V(idx) = Ke(a,b);
            end
        end
    end

    K = sparse(I, J, V, nNodes, nNodes);
end
