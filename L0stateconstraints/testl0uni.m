n=500;

beta=1;%0.0000025;
alpha=1/4;%0.0005;%0.01;
lambda=1e-4;


tol=1e-10;
h = 1/(n+1);
x = (1:n)'*h;     % nodos interiores

g = @(x) ((pi^2 - 4)*sin(pi*x)).*(x >= 1/4 & x <= 3/4) ...
       + (pi^2*sin(pi*x)).*(x < 1/4 | x > 3/4);

u_f = g(x);

Yd = (1+pi^2)*sin(pi*x);


epsilon1=1e-1;
%Yd=check_function(yd,meshdata.p);
tic;
%[u,y,mu,w,zeta,C1,DATA,iter]=ssnfrac46G(Yd,n,gamma,1/p,alpha,beta,lambda,tol,[],1000,1000);
%[uo,y,phi,z,Cost,DATA] = SSN_L0_const_FEM(meshdata, Yd,n,alpha,beta,lambda,tol,[]);  
                                   % (Yd,n,gamma,q,alpha,beta,lambda,tol,u,c1,c2)
[uo,y,phi,z,Cost,DATA]=SSN_L0_unidim(Yd,u_f,n,alpha,beta,tol,[],epsilon1);
time=toc