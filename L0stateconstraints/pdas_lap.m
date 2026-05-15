function [u,y,phi,mu] = pdas_lap(N,alpha,beta,lambda,delta,epsi,maxIt,tol,yd)
% Laplaciano 2-D con Dirichlet homogéneo
h  = 1/(N+1); 
A  = lap(N)/h^2;
n  = N^2;
% Inicialización
u = zeros(n,1); y = zeros(n,1); phi = zeros(n,1); mu = zeros(n,1); c = 1;
for k = 1:maxIt
    s      = mu/c + lambda*u + y;
    Aplus  =  s >  delta;
    Aminus =  s < -delta;
    Iset   = ~(Aplus | Aminus);
    mu(Iset) = 0;                     % condición en 𝕀_k
    % --- valores fijados de y en 𝒜_k^± ---
    y_fix = zeros(n,1);
    y_fix(Aplus)  =  delta - lambda*u(Aplus);
    y_fix(Aminus) = -delta - lambda*u(Aminus);
    % --- resolver sub-sistema libre ---
    F   = find(Iset);
    AF  = A(F,F);
    rhs = -yd(F) + mu(F) + y_fix(F);
    phi(F) = (AF*AF.') \ rhs;       % (AAᵀ) φ = rhs
    y(F)   = AF.' * phi(F);         % Ay = u  ⇒  y = A⁻¹u
    % --- actualizar u ---
    z    = phi + lambda*mu;
    idx1 = abs(z) >  sqrt(2*alpha*beta) + epsi;
    idx2 = abs(z) <  sqrt(2*alpha*beta) - epsi;
    idx3 = ~(idx1 | idx2);
    u(idx1) = (-phi(idx1) + lambda*mu(idx1))/lambda;
    u(idx2) = 0;
    u(idx3) = ((-sqrt(2*alpha*beta)+epsi)/(2*alpha*epsi))*z(idx3) + ...
              ((2*alpha*beta-epsi^2)/(2*alpha*epsi))*sign(z(idx3));
    % --- convergencia ---
    if max([norm(u,inf), norm(mu,inf)]) < tol, break; end
end
end