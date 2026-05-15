function u_new = iht_update_weighted(u, grad, areas, alpha, beta, L, b)
% Weighted IHT update for piecewise constant controls on triangles.
%
% For each triangle T, solve
%   min_v  area_T * [ grad_T * v + (L/2)(v-u_T)^2 + (alpha/2)v^2 + beta|v|_0 ]
%   s.t. |v| <= b
%
% Since area_T > 0, area cancels in the minimizer.
% Tie-breaking: choose zero.

    denom = L + alpha;

    q = (L*u - grad) / denom;

    if isinf(b)
        v = q;
    else
        v = min(max(q, -b), b);
    end

    % Compare scalar objective at v and at 0
    phi0 = (L/2) * (u.^2);

    phiv = grad .* v + (L/2) * (v - u).^2 + (alpha/2) * (v.^2);
    phiv(abs(v) > 0) = phiv(abs(v) > 0) + beta;

    u_new = zeros(size(u));
    take = phiv < phi0;
    u_new(take) = v(take);
end