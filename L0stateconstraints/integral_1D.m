function I = integral_1D(x, fvals)
% Aproxima la integral \int_0^1 f(x) dx usando trapecios
%
% Entrada:
%   x     -> nodos (vector columna o fila)
%   fvals -> valores f(x) en esos nodos
%
% Salida:
%   I     -> aproximación de la integral

    h = x(2) - x(1);

    I = h * ( ...
        0.5*fvals(1) + ...
        sum(fvals(2:end-1)) + ...
        0.5*fvals(end) ...
    );
end