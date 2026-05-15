function [uo,y,phi,z,Cost,DATA]=SSN_L0_const_FEM(Yd,alpha,mesh, beta,tol,u,epsilon1)  
 
    [K,M] = assema(mesh.p,mesh.t,1,1,1);
    LAP = K;
    DCnodes = mesh.e(1,:);
    LAP = bnodes(mesh.e,K,1); 
    
    m = length(mesh.p);
    
    if isempty(u) 
         u=0*(LAP\Yd);
    end
       
    y=LAP\bnodes(mesh.e,M,0)*u;
    mu=zeros(m,1);     
    %ya=-1*ones(m,1);
    %yb=1*ones(m,1);
    phi=LAP\bnodes(mesh.e,M,0)*(y-Yd); %modificacion seg�n la ecuaci�n 
    iter=0;    
    z = zeros(m,1);
    wo= sqrt(2*beta*alpha);
    jo= sqrt(2*beta/alpha);
    a = -4+jo;
    b = 4-jo;
    
    %===================================================================================================== 
       
    Cost=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M*u) + beta*sign(u)'*M*sign(u);
    I=speye(m,m);
    CCT=I;
    O = sparse(m,m);
    stopping=1;
    %===================================================================================================== 
    c1         = 15;
    c2         = 15;
     
     DATA=[sum(u==0),  sum(u~=0), Cost ];
    %===================================================================================================== 
    while  iter<=300 && stopping >tol 

        
            iter=iter+1;

            Y = spdiags(y,0,m,m);
            P = spdiags(phi,0,m,m);

            as1    = u + c1*(z-wo)>0;
            as2    = u + c1*(z+wo)<0;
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
            %XS  = spdiags(X1+(1+jo)*X2+X3+X4+X5,0,m,m);
            XS = I + jo*spdiags(X2/epsilon1,0,m,m); 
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
            
            
            %      y                        phi         u                  z                         
            % -------------------------------------------------------------- 
            
             G=[  LAP                        O     -bnodes(mesh.e,M,0)*XS    O              ;...                        
                 -bnodes(mesh.e,M,0)        LAP     O                        O              ;...
                  O                         I       alpha*I                  I              ;... 
                  O                         O       NS+C                     -c1*S+c2*C     ];        
                  
            
            
           
             % Right hand side                    %quitar w
            % ---------------
            
           
            
            F1 = LAP*y - bnodes(mesh.e,M,0)*(u+jo*signeps(u,epsilon1));
            %F1(DCnodes)=0;
            F2 = LAP*phi - bnodes(mesh.e,M,0)*(y-Yd);
            %F2(DCnodes)=0;
            F3 = alpha*u + phi + z ;
            F4 = u - max(0,u+c2*(z-wo)) - min(0,u+c2*(z+wo)) + max (0, (u-b) + c2*(z-wo)) + min (0, (u-a)+ c2*(z+wo));
            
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
            uo=u+jo*signeps(u,epsilon1);
            %yo=LAP\bnodes(mesh.e,M,0)*uo;
         % Collecting data
         % --------------- 
            C=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(uo'*M*uo)+  beta * sign(uo)'*M*sign(uo);
            Cost = [Cost; C];
            res  = norm(y_p_u_m);
            DATA=[DATA; sum(u==0),  res, C ];
            Rownames=[0:iter];
            Colnames={ 'sparse', 'residual','Cost' };
            shownicely(Rownames,Colnames,DATA) 
           
        
          if iter>=500 || res<=1e-7
                        break
                    end
          
         end
         
        
        end
        function s = signeps(u,epsilon1)
        s=sign(u);
        Idxeps = abs(u) <= epsilon1;
        s(Idxeps) = (u(Idxeps)/epsilon1);
        end