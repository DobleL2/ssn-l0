
%Grid size
n = 100;
m = n*n;

%Problem parameters
% alpha = 0.01;
% beta = 0.01;
% ya = -0.07;
% yb = 0.07;
% epsilon = 1e-4;

alpha = 0.001;
beta = 1.2e-4;
ya = 0;
yb = 0.24;
epsilon = 0.01;

%SSN c1 and c2
c1 = 25;
c2 = 10;

%Lavrentiev parameter
lambda = 1e-3;

%Matrix initialization
h = 1/(n+1)*sqrt(2);
%LAP = lap_dirichlet(n)/h^2;
[M,I_M] = int_pmedio(n);
I = speye(m,m);
LAP = neumann_laplacian(n)/h^2 + I;

%Function initialization
% yd = @(x,y)(10*x.*sin(5*x).*cos(7*y));
% Yd = reshape(funceval(yd,n),n*n,1);
yd = @(x,y)((x-0.5).^2+(y-0.5).^2);
Yd = reshape(funceval(yd,n),n*n,1);
u = (I+alpha*LAP^2)\(LAP*(Yd));
y = LAP\u;
phi = LAP\(Yd-y);
%for i=1:m
%    if abs(phi(i))<=sqrt(2*alpha*beta)
%        u(i)=0;        
%    end
%end    
u0 = u;%ones(size(u));
w = beta*d_h(u,1/epsilon);

%Cost initialization
Cost = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0(u)) ;
Cost2 = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0reg(u,1/epsilon)) ;

%Programm stopping parametes
stopping = 1;
DATA = [sum(u==0),  stopping, Cost Cost2];
iter = 0;

while stopping>=1e-10 && iter<=100
   iter = iter+1;
   u0 = u;
   u = ssn_l0(n, ya, yb, epsilon, alpha, beta, lambda, Yd, u, y, phi, w, LAP, M, I_M, c1, c2); %SSN solver for L1 prob
   y = LAP\u;
   phi = LAP\(Yd-y);

   %Sparsity of the optimal control
%    for i=1:m
%         if abs(phi(i))<=sqrt(2*alpha*beta)
%             u(i)=0;        
%         end
%    end    
   w = beta*d_h(u,1/epsilon);
   stopping = norm(u-u0);
   C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u) + beta * I_M'*(l0(u)) ; 
   Cost2 = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0reg(u,1/epsilon)) ;
   Cost = [Cost; C; Cost2];
   DATA = [DATA; sum(u==0),  stopping, C, Cost2];
   Rownames = [0:iter];
   Colnames = { 'Null_u'  'Resi' 'Cost_f' 'Cost_reg'};
   shownicely(Rownames,Colnames,DATA)         
end                              

function [z] = l0(u)
    z = (u ~= 0);  
end

function [z] = capped(u, epsilon)    
    z = min(abs(u)/epsilon, 1);
end

function [z] = l0reg(t,a)
    z = 1 - exp(-a * abs(t)); 
end

function [z] = DC_g(t,a)
    z = a * abs(t);  
end

function [z] = DC_h(t,a)
    z = a * abs(t) - 1 + exp(-a * abs(t));
end

function [z] = d_h(t,a)
    z = a*(1-exp(-a*abs(t))).*sign(t);
end