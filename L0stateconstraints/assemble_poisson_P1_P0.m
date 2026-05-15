function [K, M, areas, centroids, B, interior] = assemble_poisson_P1_P0(p, t)
% Assemble:
%   K = stiffness matrix for -Delta
%   M = P1 mass matrix
%   B = load matrix mapping P0 triangle control to nodal RHS
% For each triangle T, if u_T is constant on T, then contribution to RHS is
%   u_T * area(T)/3 * [1;1;1]

    nNodes = size(p,2);
    nElem  = size(t,2);

    I = zeros(9*nElem,1);
    J = zeros(9*nElem,1);
    SK = zeros(9*nElem,1);
    SM = zeros(9*nElem,1);

    BI = zeros(3*nElem,1);
    BJ = zeros(3*nElem,1);
    BS = zeros(3*nElem,1);

    areas     = zeros(nElem,1);
    centroids = zeros(nElem,2);

    idx9 = 0;
    idx3 = 0;

    for e = 1:nElem
        nodes = t(:,e);
        x = p(1,nodes);
        y = p(2,nodes);

        % Area
        area = 0.5 * abs(det([x(2)-x(1), x(3)-x(1); y(2)-y(1), y(3)-y(1)]));
        areas(e) = area;
        centroids(e,:) = [mean(x), mean(y)];

        % Gradients of P1 basis
        b = [y(2)-y(3); y(3)-y(1); y(1)-y(2)];
        c = [x(3)-x(2); x(1)-x(3); x(2)-x(1)];

        Ke = (b*b' + c*c') / (4*area);
        Me = (area/12) * [2 1 1; 1 2 1; 1 1 2];

        % Assemble K and M
        for a = 1:3
            for d = 1:3
                idx9 = idx9 + 1;
                I(idx9)  = nodes(a);
                J(idx9)  = nodes(d);
                SK(idx9) = Ke(a,d);
                SM(idx9) = Me(a,d);
            end
        end

        % Assemble B
        % RHS contribution from one constant control value on this triangle
        % is area/3 * [1;1;1]
        for a = 1:3
            idx3 = idx3 + 1;
            BI(idx3) = nodes(a);
            BJ(idx3) = e;
            BS(idx3) = area/3;
        end
    end

    K = sparse(I, J, SK, nNodes, nNodes);
    M = sparse(I, J, SM, nNodes, nNodes);
    B = sparse(BI, BJ, BS, nNodes, nElem);

    % Identify interior nodes
    tol = 1e-12;
    xb = p(1,:)';
    yb = p(2,:)';
    boundary = (abs(xb) < tol) | (abs(xb-1) < tol) | (abs(yb) < tol) | (abs(yb-1) < tol);
    interior = find(~boundary);
end