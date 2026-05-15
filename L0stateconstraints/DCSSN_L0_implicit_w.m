% SSN for optimal control problems with fractional penalization term
%  with smoothing step
function [u,y,phi,mu,w,zeta,Cost,DATA,iter,M,I_M, F4]=DCSSN_L0(n, ya,yb,gamma,alpha,beta,lambda,Yd,c1,c2)    
    m=n*n;
    tol = 1e-8;
    h= 1/(n+1);
    I = speye(m,m);
    LAP = lap(n)/h^2;
    [M,I_M] = int_pmedio(n);
    delta = gamma;
    
    %if isempty(u) 
    u=(LAP\Yd)*0;
    %end
       
    y=LAP\u;
        
    zeta=ones(m,1);
    %ya=-100;
    %yb=0.1;
    
    iter=0;
    Sh=LAP;
    
    %s=(alpha/(beta*q*(1-q)))^(1/(q-2));
    %load inversa;
       
    C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0(u)) ;
    C2 = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0reg(u,gamma)) ;

    I=speye(m,m);
    CCT=I;
    O = sparse(m,m);
    stopping=1;
   
    w =  d_h(u,gamma);
    mu = ones(m,1); 
    phi=LAP\(y-Yd-mu); %modificacion seg�n la ecuaci�n 
    F1 = Sh*y-u;
    F2 = Sh*phi - y + Yd - mu;
    F3 = alpha*CCT*u + phi + zeta - beta*w + lambda*mu  ;
    F4 = mu-max(0,c1*(lambda*u+y-yb) + mu)-min(0,c1*(lambda*u+y-ya) + mu);  % Restricciones 
    F5 = u-max(0,u+c2*(zeta-delta*beta))-min(0,u+c2*(zeta+ delta*beta));  % Sparsity
    F6 = w - d_h(u,gamma); 
    F = [F1;F2;F3;F4;F5;F6];
    
    Cost=[];
    DATA=[sum(u==0),  stopping, C, C2, sqrt(w'*M*w) , norm(F)];
    while  iter<=100 && stopping >tol 
        
            iter=iter+1;   
             
            ACT1 = spdiags(spones(max(0, c1*(lambda*u+y-yb) + mu)),0,m,m);
            ACT2 = spdiags(spones(min(0, c1*(lambda*u+y-ya) + mu)),0,m,m);
            ACTR = ACT1+ACT2;
            ACT3 = spdiags(spones(max(0, u + c2*(zeta-delta*beta) )),0,m,m); %revisar
            ACT4 = spdiags(spones(min(0, u + c2*(zeta+delta*beta))),0,m,m);
            ACTS = ACT3+ACT4;
            ACTW = spdiags(spones(dd_h(u,gamma)),0,m,m);
            %ACT3=spdiags(spones(max(0, u - ua + c*(mu +  delta*beta) )),0,m,m);
            %ACT4=spdiags(spones(min(0, u - ub + c*(mu -  delta*beta) )),0,m,m);
            %ACT=ACT1+ACT2;
            
            %ACT_w=ACT*spdiags(beta*dw,0,m,m);

            % Generalized Newton Derivative
            % -----------------------------
            
            
            %      y          phi    u            mu                  zeta                    w  
            % -------------------------------------------------------------------------------------------------------------
            
             G=[  Sh           O     -I               O                     O                 O            ;...                        
                 -I            Sh     O              -I                     O                 O            ;...
                  O            I     alpha*I          lambda*I              I                 O            ;...    
                 -c1*ACTR      O     -c1*lambda*ACTR  (I-ACTR)              O                 O           ;...         
                  O            O     I-ACTS           O                     -c2*ACTS          O
                  O            O     -ACTW            O                     O                 I];...              
                  
            
            % Right hand side                    %quitar w
            % ---------------
            %Intercambiar toda la columna de phi hacia la izquierda       
            %condest(G)
            F1 = Sh*y-u;
            F2 = Sh*phi - y + Yd - mu;
            F3 = alpha*CCT*u + phi + zeta-beta*w + lambda*mu;
            F4 = mu-max(0,c1*(lambda*u+y-yb) + mu)-min(0,c1*(lambda*u+y-ya) + mu);  
            F5 = u-max(0,u+c2*(zeta-delta*beta))-min(0,u+c2*(zeta+ delta*beta));%cambiar de signo
            F6 = w - d_h(u,gamma);
            F=[F1;F2;F3;F4;F5; F6];
             
            % Updating
            % ---------------
            y_p_mu_u_w = G\-F;

            u_old=u;  y_old=y;  phi_old=phi; w_old=w; mu_old=mu; zeta_old=zeta;   
            
            y0 = y_old+y_p_mu_u_w(1:m);           
            phi0 = phi_old+y_p_mu_u_w(m+1:2*m);
            u0 = u_old+y_p_mu_u_w(2*m+1:3*m);
            mu0 = mu_old+y_p_mu_u_w(3*m+1:4*m); 
            zeta0 = zeta_old+y_p_mu_u_w(4*m+1:5*m);
            w0 = w_old + y_p_mu_u_w(5*m+1:6*m);
            %w0=w_old+y_p_mu_u_w(5*m+1:end);
            
            % Smoothing step %%% No nos sirve en este momento
             y = y0;
             u = u0;
             phi = phi0;
             mu = mu0;
             zeta = zeta0;
             w = w0;
             %for i=1:m
             %  if abs(u(i))<s
             %      u(i)=0;
             %  end
             %end
             %u(abs(u)<s)=0;
                       
             % ---------------
              %y =  Sh\u0;
              %mu = (max(0,c1*(lambda*u0+y0-yb)+mu0)+min(0,c1*(lambda*u0+y0-ya)+mu0));
              %phi =  Sh\(y0-Yd-mu);
              %z =  lambda*u0 + beta*w0 - phi0 - alpha*u0;
%                 
              %zeta  =min(delta*beta,max(-delta*beta,zeta));
              %u= max(0, u0 + c2*(zeta0-beta*delta)) + min(0,u0 + c2* (zeta0+beta*delta));
              %w  =   correction(u,m,q,gamma,delta);
%     
             stopping =  sqrt(y_p_mu_u_w(1:m)'*M*y_p_mu_u_w(1:m))+...
                 sqrt(y_p_mu_u_w(m+1:2*m)'*M*y_p_mu_u_w(m+1:2*m))+...
             sqrt(y_p_mu_u_w(2*m+1:3*m)'*M*y_p_mu_u_w(2*m+1:3*m))+...
             sqrt(y_p_mu_u_w(3*m+1:4*m)'*M*y_p_mu_u_w(3*m+1:4*m))+...
             sqrt(y_p_mu_u_w(4*m+1:5*m)'*M*y_p_mu_u_w(4*m+1:5*m))+...
             sqrt(y_p_mu_u_w(5*m+1:end)'*M*y_p_mu_u_w(5*m+1:end));

            
         %%%VOLVER A REVISAR
            F1 = Sh*y-u;
            F2 = Sh*phi - y + Yd - mu;
            F3 = alpha*CCT*u + phi + zeta-beta*w + lambda*mu  ;
            F4 = mu-max(0,c1*(lambda*u+y-yb) + mu)-min(0,c1*(lambda*u+y-ya) + mu);
            F5 = u-max(0,u+c2*(zeta-delta*beta))-min(0,u+c2*(zeta+ delta*beta));%cambiar de signo
            F6 = w - d_h(u,gamma);
            F=[F1;F2;F3;F4;F5;F6];
      
         
         
         % Collecting data
         % --------------- 
            C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0(u)) ;
            C2 = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta * I_M'*(l0reg(u,gamma)) ;

            Cost = [Cost; C];
            DATA=[DATA; sum(u==0),  stopping, C, C2, sqrt(w'*M*w) , norm(F)];
            Rownames=[0:iter];
            Colnames={ 'Null_c'  'res' 'Cost_f' 'Cost_hub' 'norm_w','norm_F' };
            shownicely(Rownames,Colnames,DATA)         
    end
   
  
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
function [z] = dd_h(t,a)
    z = a^2*(exp(-a*abs(t)));   
end

