function y = semilinear(u)
% Resuelve -lap y + y^3 = u en (0,1)^2 con y=0 en la frontera
% usando Newton.
%
% u : vector n^2 x 1 (nodos interiores)
% n : numero de nodos interiores por direccion

    % -------------------------
    % Parametros FIJOS
    % -------------------------
    tol   = 1e-8;
    maxit = 60;
    m = length(u);
    n = sqrt(m);
    u = u(:);
    h= 1/(n+1);
    L = lap_dirichlet(n)/h^2;

    % Inicializacion
    y = zeros(m,1);          % tambien puedes probar: y = L\u;

    for k = 1:maxit
        % Residuo
        F = L*y + y.^3 - u;

        if norm(F) < tol
            return
        end

        % Jacobiano
        J = L + spdiags(3*y.^2, 0, m, m);

        % Paso de Newton
        dy = - J \ F;

        % Actualizacion
        y = y + dy;
    end

    warning('Newton no convergio en %d iteraciones', maxit);
end
