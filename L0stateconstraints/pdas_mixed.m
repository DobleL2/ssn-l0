n = 100;
h = 1/(n+1);
Sh = lap_dirichlet(n)/h^2;
m = n^2;
O = sparse(m,m);
I = speye(m,m);
[M,I_M] = int_pmedio(n);

u =  ones(m,1);
y = Sh\u;

yd=@(x,y)(10);
Yd=reshape(funceval(yd,n),n*n,1);

p = Sh\(y-Yd);
mu = sparse(m,1);

lambda = 0.5;
alpha = 1e-3;
beta = 1;
delta = 50;
%epsilon = 1e-4;
j = sqrt(2*alpha*beta);

A_a = spdiags(spones(min(0,mu + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y+delta))),0,m,m);
A_b = spdiags(spones(max(0,mu + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y-delta))),0,m,m);
A_f = A_a + A_b; 
I_c = I - A_f; 

C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u);
res = 1;
act = sum(abs(lambda*u+y)<=delta);
DATA = [C, res, act];

for k = 1:100
    A_a = spdiags(spones(min(0,mu + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y+delta))),0,m,m);
    A_b = spdiags(spones(max(0,mu + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y-delta))),0,m,m);
    A_f = A_a + A_b; 
    I_c = I - A_f;    
    u_ant = u;
    mu_ant = mu;
    p_ant = p;
        %   y      u            p      mu  
        %----------------------------
    G =[    Sh    -I            O       O           ;...
            -I     O            Sh      -I          ;...  
            O      alpha*I      I      lambda*I    ;...
            A_f    lambda*A_f   O       I_c         ];
    
    b = sparse(m,1);
    b(mu + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y+delta)<0) = -delta;
    b(mu + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y-delta)>0) = delta;
    
    f = [zeros(m,1); -Yd; zeros(m,1); b];
    
    y_u_p_mu = G\f;
    
    y = y_u_p_mu(1:m);
    u = y_u_p_mu(m+1 : 2*m);
    p = y_u_p_mu(2*m+1 : 3*m);
    mu = y_u_p_mu(3*m+1:4*m); 

    idx = abs(p_ant + lambda * mu_ant) > j;
    u(idx) = (-1/alpha) * (p(idx) + lambda * mu(idx));
    u(~idx) = 0;

    C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u);
    res = norm(u-u_ant);
    act = sum(abs(lambda*u+y)<=delta);
    DATA=[DATA; C, res, act];
    Rownames=[0:k];
    Colnames={ 'Costo'  'u-u_ant' 'act' };
    shownicely(Rownames,Colnames,DATA) 

    if norm(u-u_ant)<=1e-10
        break
    end
    
end

