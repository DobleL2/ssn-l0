% SSN for optimal control problems L1
%  with smoothing step
%  use testpdas.m to execute example
function [uo,y,phi,z,Cost,DATA]=SSN_L00(Yd,n,alpha,beta,tol,u,epsilon1)  
 
    m=n*n;
    h= 1/(n+1);
    LAP = lap_dirichlet(n)/h^2; 
    [M,~] = int_pmedio(n);
    
    
    if isempty(u) 
         u=(LAP\Yd);
    end
    %epsilon1 = 1e-1;   
    y=LAP\u;
    mu=ones(m,1);     
    ya=-1*ones(m,1);
    yb=1*ones(m,1);
    phi=LAP\(y-Yd-mu); %modificacion seg�n la ecuaci�n 
    iter=0;
    Sh=LAP;
    z = zeros(m,1);
    wo= sqrt(2*beta*alpha);
    jo= sqrt(2*beta/alpha);
    a = -4+jo;
    b = 4-jo;
    
    %===================================================================================================== 
       
    Cost=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u)+ beta*h*sum(u~=0);
    I=speye(m,m);
    CCT=I;
    O = sparse(m,m);
    stopping=1;
    %===================================================================================================== 
    
    c1         = 20;%alpha*lambda^(-2);
    c2         = 50;
     
     DATA=[sum(u==0),  sum(u~=0), Cost ];
    %===================================================================================================== 
    while  iter<=300 && stopping >tol 

        
            iter=iter+1;

            Y = spdiags(y,0,m,m);
            P = spdiags(phi,0,m,m);

            as1    = u + c2*(z-wo)>0;
            as2    = u + c2*(z+wo)<0;
            S   = spdiags(as1+as2,0,m,m);
            NS  = I-S;

            as3 = u-b + c2*(z-wo)>0;
            as4 = u-a + c2*(z+wo)<0;
            C = spdiags(as3+as4,0,m,m);

            X1  = u < -epsilon1 ; 
            X2  = abs(u)<epsilon1;
            X3  = u > epsilon1;
            X4  = u == -epsilon1;
            X5  = u == epsilon1;
            XS  = spdiags(X1+(1+jo)*X2+X3+X4+X5,0,m,m);

            %up_act = c1*(lambda*u+y-yb) + mu>0;
            %ACT1   = spdiags(up_act,0,m,m);
            %lo_act = c1*(lambda*u+y-ya) + mu<0;
            %ACT2   = spdiags(lo_act,0,m,m);
            %ACTR   = ACT1+ACT2;
            %noactr = ~(lo_act+up_act);
            %NOACTR = spdiags(noactr,0,m,m);

            
            %----
            %ACT_MIX = ACTR;

            %    N e w t o n         D e r i v a t i v e 
            % -------------------------------------------------------------
            
            
            %      y          phi         u                  z         mu                   
            % -------------------------------------------------------------- 
            
             G=[  Sh    O     -XS             O              ;...                        
                 -I     Sh     O              O              ;...
                  O     I         alpha*I     I              ;... 
                  O     O         NS+C       -c2*S+c2*C     ];        
                  
            
            
           
             % Right hand side                    %quitar w
            % ---------------
            F1 = Sh*y-u-jo*signeps(u,epsilon1);
            F2 = Sh*phi-(y-Yd);
            F3 = phi+alpha*u + z;
            F4 = u - max(0,u+c2*(z-wo)) - min(0,u+c2*(z+wo)) + max (0, (u-b) + c2*(z-wo)) + min (0, (u-a)+ c2*(z+wo));
            %F5 = (mu - max(0,c1*(lambda*u+y-yb) + mu) - min(0,c1*(lambda*u+y-ya) + mu));
            
            F=[F1;F2;F3;F4];
             
            % Asigning and Updating
            % ---------------------
            y_p_u_m = -G\F;

            u_old=u;  y_old=y;  phi_old=phi;  z_old=z; mu_old=mu;  
            
            dy   = y_p_u_m(1:m);           
            dphi = y_p_u_m(m+1:2*m);
            du   = y_p_u_m(2*m+1:3*m);
            dz   = y_p_u_m(3*m+1:4*m);  
            %dmu  = y_p_u_m(4*m+1:5*m);          
            %     
            y   = y+dy;
            phi = phi+dphi;
            u   = u + du;
            z   = z + dz;
            %mu  = mu+dmu;
            %epsilon1 =epsilon1*0.9;
            uo=u+jo*sign(u); 
         % Collecting data
         % --------------- 
            C=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(uo'*M*uo)+  beta * (1/n)^2*(sum(uo~=0));
            Cost = [Cost; C];
            res  = norm(y_p_u_m);
            DATA=[DATA; sum(u==0),  res, C ];
            Rownames=[0:iter];
            Colnames={ 'sparse', 'residual','Cost' };
            shownicely(Rownames,Colnames,DATA) 
           
        
          if iter>=300 || res<=1e-7
                        break
                    end
          
         end
         
        
        end
        function s = signeps(u,epsilon1)
        s=sign(u);
        Idxeps = abs(u) <= epsilon1;
        s(Idxeps) = (u(Idxeps));
        end