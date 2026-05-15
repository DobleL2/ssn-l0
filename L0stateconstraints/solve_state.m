function [yfull, yi] = solve_state(Kii, B, u, nNodes, interior)
% Solve -Delta y = u, y=0 on boundary
% with P1/P0 discretization

    rhs = B * u;

    yi = Kii \ rhs(interior);

    yfull = zeros(nNodes,1);
    yfull(interior) = yi;
end