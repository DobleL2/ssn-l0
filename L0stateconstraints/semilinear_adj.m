function p = semilinear_adj(y, yd)
% Resuelve el problema adjunto:
%   -lap p + 3*y^2 .* p = y - yd
% en (0,1)^2 con p = 0 en la frontera
%
% Entradas:
%   y  : solucion del estado (n^2 x 1)
%   yd : estado deseado      (n^2 x 1)
%
% Salida:
%   p  : solucion adjunta    (n^2 x 1)

    % -------------------------
    % Parametros FIJOS
    % -------------------------
    tol   = 1e-10;
    maxit = 40;

    % Asegurar vectores columna
    y  = y(:);
    yd = yd(:);

    % Calcular n
    m = length(y);
    n = round(sqrt(m));

    if n^2 ~= m
        error('El tamaño de y no es un cuadrado perfecto.');
    end

    % Mallado
    h = 1/(n+1);

    % Laplaciano discreto (Dirichlet homogéneo)
    L = lap_dirichlet(n) / h^2;

    % Operador adjunto
    A = L + spdiags(3*y.^2, 0, m, m);

    % Término derecho
    rhs = y - yd;

    % Inicializacion
    p = zeros(m,1);

    % Iteracion (estructura identica al semilineal)
    for k = 1:maxit
        r = A*p - rhs;

        if norm(r) < tol
            return
        end

        dp = - A \ r;
        p  = p + dp;
    end

    warning('semilinear_adj no convergio en %d iteraciones', maxit);
end
