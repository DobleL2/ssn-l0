%n=100;
%N=n;

clear
clc


load mesh1.mat
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
%[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
%[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
%[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
% [meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
% [meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
%[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');

%n=length(meshdata.p);
%gamma=1000;
beta=0.01;
alpha=0.01;

%u = zeros(length(meshdata.p),1);

tol=1e-10;
yd=@(x,y)(10*x.*sin(5*x).*cos(7*y));
%Yd=reshape(funceval(yd,n),n*n,1);
epsilon1=1e-4;
Yd=check_function(yd,meshdata.p);
tic;
%[u,y,mu,w,zeta,C1,DATA,iter]=ssnfrac46G(Yd,n,gamma,1/p,alpha,beta,lambda,tol,[],1000,1000);
[uo,y,phi,z,Cost,DATA] = SSN_L0_FEM_01(Yd,alpha,meshdata, beta,tol,[],epsilon1);  
                                  
%[uo,y,phi,z,Cost,DATA]=SSN_L0_unidim(Yd,n,alpha,beta,tol,[],epsilon1);
time=toc

surf_pdecte(meshdata,uo)