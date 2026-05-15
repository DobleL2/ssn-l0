clear all
tt=0.01;
% Exact solution Nel=2000
[xh,uh,yh,pqh,Muh,Np]=timo_ssn(tt,12800);
x_ex=xh(1:2:12801)';
u_ex=uh(1:2:12800);
[x,uh0,yh0,pqh0,Mu0,Np0]=timo_ssn(tt,6400);
error_l2_u1=sqrt((uh0-u_ex)'*Mu0*(uh0-u_ex));
% Set of discretization sizes for comparizon
eta=[100 200 400 800 1280 1600 3200]
Nel=500;
for i=1:length(Nel_test)

    [x1,uh1,yh1,pqh1,Mu,Np1]=timo_ssn(tt,Nel);

end