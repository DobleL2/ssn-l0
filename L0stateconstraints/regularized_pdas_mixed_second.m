n = 120;
h = 1/(n+1);
Sh = lap_dirichlet(n)/h^2;
m = n^2;
O = sparse(m,m);
I = speye(m,m);
[M,I_M] = int_pmedio(n);

u =  1*ones(m,1);
y = Sh\u;

yd=@(x,y)(5*exp(x*y));
Yd=reshape(funceval(yd,n),n*n,1);

p = Sh\(y-Yd);
mu1 = ones(m,1);
mu2 = ones(m,1);

lambda = 1e-4;
alpha = 1e-3;
beta = 3e-3;
delta = 5;
epsilon1 = 4e-2;
gamma = 1e6;
j = sqrt(2*alpha*beta);
c1 = alpha*lambda^(-2);
A_a = spdiags(spones(min(0,mu1 + c1*(lambda*u+y+delta))),0,m,m);
A_b = spdiags(spones(max(0,mu1 + c1*(lambda*u+y-delta))),0,m,m);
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
DATA = [C, sum(u)==0, res, act, NaN, NaN];

for k = 1:300
    up_act = c1*(lambda*u+y-delta) + mu1>0;
    ACT1   = spdiags(up_act,0,m,m);
    lo_act = c1*(lambda*u+y+delta) + mu1<0;
    ACT2   = spdiags(lo_act,0,m,m);
    up_act_s = gamma*(y-delta)>0;
    MY_b = spdiags(up_act_s,0,m,m);
    lo_act_s = gamma*(y+delta)<0;
    MY_a = spdiags(lo_act_s,0,m,m);

    condition = abs(p+lambda*mu1)>j;    
    Om_1 = spdiags(condition,0,m,m);
    A = ACT1+ACT2;
    A_0 = A.*Om_1;
    I_c = I - A;
    MY = (MY_a + MY_b);
    MY1 = (MY_a + MY_b).*(I-Om_1);
    u_ant = u;
    mu_ant1 = mu1;
    mu_ant2 = mu2;
    p_ant = p;
        %   y                         u                      p      mu1            
        %--------------------------------------------------------------------------
    G =[    Sh                       -I                     O       O             ;...
            -I                       O                      Sh      -I           ;...  
            O                       alpha*Om_1+(I-Om_1)    Om_1   lambda*Om_1    ;...
            A_0-gamma*MY1            lambda*A_0             O       I_c*Om_1+(I-Om_1)   ]      ;...
               
    
    b = sparse(m,1);
    b(logical(condition.*lo_act)) = -delta;
    b(logical(condition.*up_act)) = +delta;
    b(logical((1-condition).*lo_act_s)) = -delta;
    b(logical((1-condition).*up_act_s)) = +delta;
    
    
    f = [zeros(m,1); -Yd; zeros(m,1); b];
    
    y_u_p_mu1_mu2 = G\f;
    
    y = y_u_p_mu1_mu2(1:m);
    u = y_u_p_mu1_mu2(m+1 : 2*m);
    p = y_u_p_mu1_mu2(2*m+1 : 3*m);
    mu1 = y_u_p_mu1_mu2(3*m+1:4*m);
   

    idx1 = abs(p_ant + lambda * mu_ant1) > j + epsilon1;
    idx2 = abs(p_ant + lambda * mu_ant1) < j - epsilon1;
    idx3 = ~(idx1 | idx2);

    u(idx1) = (-1/alpha) * (p(idx1) + lambda * mu1(idx1));
    u(idx2) = 0;
    u(idx3) = (-(j+epsilon1)/(2*alpha*epsilon1))*(p(idx3)+lambda*mu1(idx3)) +...
              (2*alpha*beta-epsilon1^2)/(2*alpha*epsilon1)*sign(p_ant(idx3)+lambda*mu_ant1(idx3));

    C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u);
    res = norm(u-u_ant);
    act = sum(condition);
    DATA=[DATA; C, sum(u==0), res, act, sum(lo_act+up_act), sum(lo_act_s+up_act_s)];
    Rownames=[0:k];
    Colnames={ 'Costo' 'sum(u==0)' 'u-u_ant' 'nonsparse','active1','active2' };
    shownicely(Rownames,Colnames,DATA) 
    if norm(u-u_ant)<=1e-10
        break
    end    
end