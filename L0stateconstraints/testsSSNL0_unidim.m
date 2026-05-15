clear; clc;

% ---------------------------
% Parámetros del problema
% ---------------------------
alpha = 1/4;   
beta  = 1;   
tol   = 1e-8;  

% Lista de epsilons y n
eps_list = 10.^(-(1:5));                 
n_list   = [100 200 500 1000 5000 10000 50000];

% ---------------------------
% Definir solución exacta
% ---------------------------
u_exact = @(x) 4*sin(pi*x) .* (x >= 1/4 & x <= 3/4);

g = @(x) ((pi^2 - 4)*sin(pi*x)).*(x >= 1/4 & x <= 3/4) ...
       + (pi^2*sin(pi*x)).*(x < 1/4 | x > 3/4);

yd  = @(x) (1+pi^2)*sin(pi*x);

% ---------------------------
% Matrices de salida
% ---------------------------
Err     = zeros(length(n_list), length(eps_list));
IterMat = zeros(length(n_list), length(eps_list));

for i = 1:length(n_list)
    n = n_list(i);

    % Malla 1D en [0,1]
    h = 1/(n+1);
    x = (1:n)' * h;    

    u_f = g(x);   
    Yd = yd(x);

    % Solución exacta evaluada en la misma malla
    uex_vals = u_exact(x);

    for j = 1:length(eps_list)
        epsilon1 = eps_list(j);

        % Ejecutar tu método
        [uo,y,phi,z,Cost,DATA] = SSN_L0_unidim(Yd,u_f,n,alpha,beta,tol,[],epsilon1);

        % Número de iteraciones ejecutadas
        num_iter = size(DATA,1);
        IterMat(i,j) = num_iter;

        % Asegurar vectores columna
        uo       = uo(:);
        uex_vals = uex_vals(:);

        % Error L2 en [0,1]
        err_vec = (uo - uex_vals).^2;
        Err(i,j) = sqrt(integral_1D(x, err_vec));

        % Reporte inmediato por pantalla
        fprintf('n = %4d, epsilon = %.0e, iter = %3d, error = %.6e\n', ...
                n, epsilon1, num_iter, Err(i,j));
    end
end

% ---------------------------
% Mostrar tabla de errores
% ---------------------------
varNames = cell(1, length(eps_list));
for j = 1:length(eps_list)
    varNames{j} = sprintf('eps_%1.0e', eps_list(j));
    varNames{j} = strrep(varNames{j}, '-', 'm');
end

RowNames = cell(1, length(n_list));
for i = 1:length(n_list)
    RowNames{i} = sprintf('n_%d', n_list(i));
end

T_err = array2table(Err, 'VariableNames', varNames, 'RowNames', RowNames);
T_iter = array2table(IterMat, 'VariableNames', varNames, 'RowNames', RowNames);

disp('Tabla de errores L2: filas = n, columnas = epsilon')
format shorte
disp(T_err)

disp('Tabla del numero de iteraciones: filas = n, columnas = epsilon')
format short
disp(T_iter)