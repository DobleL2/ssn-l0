clear; clc;

%--------------------------------------------------
% Parámetros fijos
%--------------------------------------------------
alpha  = 0.01;
lambda = 0;
tol    = 1e-11;
eps1   = 1e-4;
c2     = 100;
u0     = [];

% número de nodos interiores
n = 128;
h = 1/(n+1);

% valores de beta
beta_list = [0.5, 0.1, 0.05, 0.01, 0.005, 0.001];
nb = length(beta_list);

%--------------------------------------------------
% Definir Yd
%--------------------------------------------------
x = (1:n)'*h;

yd=@(x,y)(10*x.*sin(5*x).*cos(7*y));
Yd=reshape(funceval(yd,n),n*n,1);

%--------------------------------------------------
% Inicializar resultados
%--------------------------------------------------
IterTable = zeros(1,nb);
N0Table   = zeros(1,nb);
C1Table   = zeros(1,nb);

tol_zero = 1e-10;

%--------------------------------------------------
% Loop en beta
%--------------------------------------------------
for j = 1:nb
    beta = beta_list(j);

    [uo,y,phi,z,Cost,DATA] = SSN_L0(Yd,n,alpha,beta,tol,u0,eps1,c2);

    % Número de iteraciones
    IterTable(j) = size(DATA,1);

    % N0 = número de nodos interiores donde uo es no nulo
    N0Table(j) = sum(abs(uo) > tol_zero);

    % Conjunto crítico C1
    threshold = sqrt(2*alpha*beta);
    C1 = (abs(phi) >= threshold - h^2) & (abs(phi) <= threshold + h^2);
    C1Table(j) = sum(C1);
end

%--------------------------------------------------
% Construir UNA sola tabla tipo paper
%--------------------------------------------------
TableData = [IterTable; N0Table; C1Table];

colNames = cell(1,nb);
for j = 1:nb
    colNames{j} = num2str(beta_list(j), '%.3g');
end

rowNames = {'No. of iterates', 'N0', '|C1|'};

T = array2table(TableData, ...
    'VariableNames', matlab.lang.makeValidName(colNames), ...
    'RowNames', rowNames);

disp('Tabla tipo paper:')
disp(T)