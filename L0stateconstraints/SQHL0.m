%function[u,y,k]=SQH(n,alpha,beta,q,Yd)
n=80;
m=n*n;
alpha=0.012;                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              ;
beta=0.09;
q=0;
epsilon=0.002;
kappa=1e-10;
sigma=10;
zeta=0.7;
eta=5e-10;
a=-50;
b=50;
p_opt=(2*(1-q)*(alpha+epsilon)^(1-q)*beta)^(1/(2-q))+beta*q*(2*(1-q)*beta/(alpha+epsilon))^(-(1-q)/(2-q));
%yd=@(x,y)(10*(x+y).^2*sin(16*x)*sin(16*y));
%yd=@(x,y)(sin(7*x).*exp(3*(x-0.5)^2+5*(y-0.5)^2));
yd=@(x,y)(500*exp(-sqrt((x-0.125).^2+(y-0.5).^2)/0.05))-1;
Yd=reshape(funceval(yd,n),n*n,1);
h=1/(n+1);
LAP = lap_dirichlet(n)/h^2;
[M,I_M] = int_pmedio(n);
I=speye(m,m);
u=(I+alpha*LAP^2)\(LAP*(Yd))*0;
%u=0.1*u;
y=semilinear(u);
p=(LAP+3*spdiags(y.^2,0,m,m))\(y-Yd);
u_ant=ones(m,1);
tau=norm(u-u_ant);
Cost1=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0(u));
%flag=0;
k=0;
%
DATA=[sum(u==0),  tau, Cost1];
while  norm(u-u_ant)^2>=kappa && k<100
    u_ant=u;
    y_ant=y;
    p_ant=p;
    Cost1=(0.5)*(y_ant-Yd)'*M*(y_ant-Yd) + (alpha/2)*(u_ant'*M*u_ant) + beta*I_M'*l0(u);
    for i=1:m
        if abs(p_ant(i)-2*epsilon*u_ant(i))<=p_opt
            u(i)=0;
        else
        f=@(t)((alpha/2+epsilon)*t.^2+beta*l0(t)+(p_ant(i)-2*epsilon*u_ant(i))*t);
            u(i)=fminbnd(f,a,b);
            if abs(u(i)-a)<=1e-4
                u(i)=a;
            end
            if abs(u(i)-b)<=1e-4
                u(i)=b;
            end
        end
    end
    y=semilinear(u); p=(LAP+3*spdiags(y.^2,0,m,m))\(y-Yd); tau=norm(u-u_ant);
    Cost2=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0(u));
    if Cost2-Cost1>-eta*tau
        epsilon=sigma*epsilon; u=u_ant; y=y_ant; p=p_ant;
    else
        epsilon=zeta*epsilon;
    end
   k=k+1;
   DATA=[DATA; sum(u==0),  tau, Cost2];
   Rownames= 0:k;
   Colnames={ 'Null_u',  'Tau', 'Cost_act'};
   shownicely(Rownames,Colnames,DATA)
end
function val = l0(t)
    val = double(t ~= 0);
end