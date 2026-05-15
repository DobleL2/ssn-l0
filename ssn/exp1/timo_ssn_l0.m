clc
clear all
% close all

% Parameters
tt = 0.2;
Nel = 1000;
Np = 2*(Nel-1);
h = 1/Nel;
xx = 0:h:1;

solow = 1:2:Np;

nu  = 0.1;        % L2 penalization
eta = 0.00007;    % L0 penalization

lb = -1e-3;
ub = 110.05;

% Source
b = zeros(Np,1);
b(1:2:Np) = h;

% Matrices
[Sh,Mh] = eigenbeamreducida(Nel,tt);

filcole1 = [1 2 2*Nel+1 2*Nel+2];

Sh(filcole1,:) = [];
Sh(:,filcole1) = [];
Mh(filcole1,:) = [];
Mh(:,filcole1) = [];

Mhw = Mh(solow,solow);
Mu = h*speye(Nel,Nel);

% Projection Uh -> Vh
i1 = 1:2:Np;
j1 = 1:Nel-1;
s1 = ones(1,Np/2);

i2 = 1:2:Np;
j2 = 2:Nel;
s2 = ones(1,Np/2);

proj = sparse(i1,j1,s1,Np,Nel) + sparse(i2,j2,s2,Np,Nel);
proj = 0.5*proj;

% Initial values
iter = 0;
res = 1;

uh  = ones(Nel,1);
yh  = sparse(Np,1);
pqh = sparse(Np,1);
lam = sparse(Nel,1);

E = speye(Np,Np);
E(:,2:2:Np) = 0;

proj2 = speye(Nel,Np/2);

% Semismooth Newton L0
while res >= 1e-7

    iter = iter + 1;

    % ============================================================
    % Active / inactive sets for L0
    % ============================================================

    z = uh + (1/nu)*lam;

    Pz = min(max(z,lb),ub);

    cost_0 = 0.5*z.^2;
    cost_P = 0.5*(Pz-z).^2 + eta/nu;

    if ~(lb <= 0 && 0 <= ub)
        cost_0 = inf(size(z));
    end

    I0_vec    = cost_0 <= cost_P;
    Ifree_vec = (~I0_vec) & (z > lb) & (z < ub);
    Ilb_vec   = (~I0_vec) & (z <= lb);
    Iub_vec   = (~I0_vec) & (z >= ub);

    I0    = spdiags(double(I0_vec),0,Nel,Nel);
    Ifree = spdiags(double(Ifree_vec),0,Nel,Nel);
    Ilb   = spdiags(double(Ilb_vec),0,Nel,Nel);
    Iub   = spdiags(double(Iub_vec),0,Nel,Nel);

    % ============================================================
    % Generalized Newton derivative
    % ============================================================

    G = [ Sh               -(h*proj)                 sparse(Np,Np)   sparse(Np,Nel); ...
          sparse(Nel,Np)   nu*speye(Nel,Nel)         proj'           speye(Nel,Nel); ...
          -h*E             sparse(Np,Nel)            Sh              sparse(Np,Nel); ...
          sparse(Nel,Np)   I0 + Ilb + Iub            sparse(Nel,Np)  -(1/nu)*Ifree ];

    % ============================================================
    % Residual
    % ============================================================

    yh1 = sparse(Np,1);
    yh1(1:2:Np) = yh(1:2:Np);

    F4 = I0*uh ...
       + Ifree*(uh - z) ...
       + Ilb*(uh - lb*ones(Nel,1)) ...
       + Iub*(uh - ub*ones(Nel,1));

    F = [ Sh*yh - h*proj*uh - b; ...
          nu*uh + proj2*pqh(solow) + lam; ...
          Sh*pqh - h*yh1; ...
          F4 ];

    % Newton step
    U = G\(-F);

    u_old  = uh;
    y_old  = yh;
    pq_old = pqh;
    lam_old = lam;

    yh  = y_old  + U(1:Np);
    uh  = u_old  + U(Np+1:Np+Nel);
    pqh = pq_old + U(Np+Nel+1:2*Np+Nel);
    lam = lam_old + U(2*Np+Nel+1:end);

    res = sqrt((y_old-yh)'*Mh*(y_old-yh)) ...
        + norm(u_old-uh) ...
        + sqrt((pq_old-pqh)'*Mh*(pq_old-pqh));

    fprintf('iter = %d, res = %.4e\n',iter,res);

end

% Final state
y = Sh\(h*proj*uh + b);

wt = y(1:2:Np);
Ot = y(2:2:Np);

% Objective L0
Phi1 = 0.5*(wt)'*(Mh(1:2:Np,1:2:Np)/h)*(wt) ...
     + (nu/2)*(uh'*uh) ...
     + eta*sum(abs(uh) > 1e-12);

iter
Phi1