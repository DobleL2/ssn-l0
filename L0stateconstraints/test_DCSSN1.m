close all
n=200;
N=n;
gamma=100;
lambda=1e-4;
alpha = 0.005;
beta = 0.0001;
ya = -0.1;
yb = 0.154;
%yd=@(x,y)(1500*exp(-sqrt((x-0.5).^2+(y-0.5).^2)/0.05));
yd=@(x,y)(atan(100*((x-0.5).^2+(y-0.5).^2))-1);
%yd = @(x,y)((x-0.5).^2+(y-0.5).^2);
Yd=reshape(funceval(yd,n),n*n,1);
% n=65;
% N=n;
% gamma=4000;
% beta=0.0002
% alpha=0.25
% yd=@(x,y)(exp(-cos(2*pi*x*y).^2/0.1));
% Yd=reshape(funceval(yd,n),n*n,1);
% tol = 1e-5
tic;
c1=300;
c2=150;

[u,y,phi,mu,w,zeta,Cost,DATA,iter,M,I_M,F]=DCSSN_L0_implicit_w(n,ya,yb,gamma,alpha,beta,lambda,Yd,c1,c2);
                                   % (Yd,n,gamma,q,alpha,beta,lambda,tol,u,c1,c2) 
time=toc;
from=1;
plot_res