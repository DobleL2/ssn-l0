
clear all
tt=0.0001;
% Exact solution Nel=2000
[xh,uh,yh,pqh,Muh,Np]=timo_oesome1(tt,12800);
x_ex=xh(1:2:12801)';
u_ex=uh(1:2:12800);
[x,uh0,yh0,pqh0,Mu0,Np0]=timo_oesome1(tt,6400);
error_l2_u1=sqrt((uh0-u_ex)'*Mu0*(uh0-u_ex));
% Set of discretization sizes for comparizon
Nel_test=[100 200 400 800 1280 1600 3200]

for i=1:length(Nel_test)
    x_ex=xh(1:12800/Nel_test(i):12801)';
    [x1,uh1,yh1,pqh1,Mu,Np1]=timo_oesome1(tt,Nel_test(i));
    u_ex=uh(1:12800/Nel_test(i):12800);
    error_l2_u(i)=sqrt((uh1-u_ex)'*Mu*(uh1-u_ex))
    norm_u=sqrt(u_ex'*Mu*u_ex);
    h=(1/Nel_test(i));
    rel(i)=error_l2_u(i)/h^0.75
    EOC(i)=(log(error_l2_u(i)) - log(error_l2_u1))/(log(h)-log(1/6400))
end