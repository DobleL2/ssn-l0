function[w_u]=correction(u,epsilon,m,beta)
w_u=zeros(m,1);
for i=1:m
    if abs(u(i)) > epsilon
        w_u(i)=(beta/epsilon)*sign(u(i));
    end      
end