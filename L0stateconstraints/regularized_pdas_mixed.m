n = 100;
h = 1/(n+1);
Sh = lap_dirichlet(n)/h^2;
m = n^2;
O = sparse(m,m);
I = speye(m,m);
[M,I_M] = int_pmedio(n);

u =  ones(m,1);
y = Sh\u;

yd=@(x,y)(exp((x-0.5)^2+(y-0.5)^2));
Yd=reshape(funceval(yd,n),n*n,1);
mu1 = ones(m,1);
mu2 = ones(m,1);

p = Sh\(y-Yd+mu1+mu2);

lambda = 1e-8;
alpha = 1e-3;
beta = 1e-20;
delta = 0.01;
epsilon = 1e-3;
gamma = 1e4;
j = sqrt(2*alpha*beta);

A_a = spdiags(spones(min(0,mu1 + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y+delta))),0,m,m);
A_b = spdiags(spones(max(0,mu1 + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y-delta))),0,m,m);
MY_a = spdiags(spones(min(0,gamma*(y+delta))),0,m,m);
MY_b = spdiags(spones(max(0,gamma*(y-delta))),0,m,m);
condition = abs(p)>j;    
Om_1 = spdiags(condition,0,m,m);
A_f = A_a + A_b;
A = A_f.*Om_1;
A_0 = A_f*(I-Om_1);
I_c = I - A;
MY = (MY_a + MY_b).*(I-Om_1);

C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u);
res = 1;
act = sum(abs(lambda*u+y)<=delta);
DATA = [C, sum(u)==0, res, act];

for k = 1:100
    A_a = spdiags(spones(min(0,mu1 + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y+delta))),0,m,m);
    A_b = spdiags(spones(max(0,mu1 + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y-delta))),0,m,m);
    MY_a = spdiags(spones(min(0,gamma*(y+delta))),0,m,m);
    MY_b = spdiags(spones(max(0,gamma*(y-delta))),0,m,m);
    condition = abs(p)>j;    
    Om_1 = spdiags(u.*condition,0,m,m);
    A_f = A_a + A_b;
    A = A_f*Om_1;
    A_0 = A*(I-Om_1);
    I_c = I - A;
    MY = MY_a + MY_b;
    u_ant = u;
    mu_ant1 = mu1;
    mu_ant2 = mu2;
    p_ant = p;
        %   y      u            p      mu1          mu2  
        %------------------------------------------------
    G =[   -I          O            Sh      -I          -I  ;...
            Sh          -I            O       O           O   ;...
            O           alpha*Om_1    Om_1   lambda*Om_1   O   ;...
            A           lambda*A       O       I_c         O   ;...
            -gamma*MY    O            A_0     O           I  ];
    
    b = sparse(m,1);
    b(mu1 + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y+delta)<0) = -delta;
    b(mu1 + alpha*lambda^(-1)*u + alpha*lambda^(-2)*(y-delta)>0) = delta;
    b = b .* condition;
    
    f = [zeros(m,1); -Yd; zeros(m,1); b; zeros(m,1)];
    
    y_u_p_mu1_mu2 = G\f;
    
    y = y_u_p_mu1_mu2(1:m);
    u = y_u_p_mu1_mu2(m+1 : 2*m);
    p = y_u_p_mu1_mu2(2*m+1 : 3*m);
    mu1 = y_u_p_mu1_mu2(3*m+1:4*m);
    mu2 = y_u_p_mu1_mu2(4*m+1:end);

    % idx1 = abs(p_ant + lambda * mu_ant) > j + epsilon;
    % idx2 = abs(p_ant + lambda * mu_ant) < j - epsilon;
    % idx3 = ~(idx1 | idx2);
    % 
    % u(idx1) = (-1/alpha) * (p(idx1) + lambda * mu(idx1));
    % u(idx2) = 0;
    % u(idx3) = (-(j+epsilon)/(2*alpha*epsilon))*(p(idx3)+lambda*mu(idx3)) +...
    %           (2*alpha*beta-epsilon^2)/(2*alpha*epsilon)*sign(p_ant(idx3)+lambda*mu_ant(idx3));

    C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u);
    res = norm(u-u_ant);
    act = sum(abs(lambda*u+y)<=delta);
    DATA=[DATA; C, sum(u==0), res, act];
    Rownames=[0:k];
    Colnames={ 'Costo' 'sum(u==0)' 'u-u_ant' 'act' };
    shownicely(Rownames,Colnames,DATA) 
    if norm(u-u_ant)<=1e-10
        break
    end
    
end

