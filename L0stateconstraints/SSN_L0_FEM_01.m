function [uo,y,phi,z,Cost,DATA]=SSN_L0_FEM_01(Yd,alpha,mesh,beta,tol,u,epsilon1)  
     
    [ar,~, ~, ~] = pdetrg(mesh.p,mesh.t);

    k=length(mesh.p);
    m=length(mesh.t);
    [K,M] = assema(mesh.p,mesh.t,1,1,1);
    LAP = K;
    Int10 = interpL1L0(mesh);
    [Npc, M00] = massL0toL1(mesh);
    DCnodes = mesh.e(1,:);
    LAP = bnodes(mesh.e,K,1);    
    
    u = sparse(m,1);

    %if isempty(u) 
         %u=0*(LAP\Yd);
    %end
    
    f = u; 

    bu = Npc*(f+u); %lado derecho a partir de u +f
    bu(DCnodes)=0;

    y=LAP\bu;   


    mu=zeros(m,1);     
    
    byyd = M*(y-Yd); %lado derecho a partir de byyd
    byyd(DCnodes)=0;    
    phi =LAP\byyd;

    iter=0;    
    z = zeros(m,1);
    wo= sqrt(2*beta*alpha);
    jo= sqrt(2*beta/alpha);
    a = -4+jo;
    b = 4-jo;

   
    
    
    %===================================================================================================== 
       
    Cost=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M00*u) + beta*sum(ar' .* (abs(u) > 1e-10));
    
    I=speye(m,m);
    
    O00 = sparse(m,m);
    O11 = sparse(k,k);
    O10 = sparse(k,m);

    stopping=1;
    %===================================================================================================== 
    c1         = 15;
    c2         = 15;
     
     DATA=[sum(u==0),  sum(u~=0), Cost ];
    %===================================================================================================== 
    while  iter<=300 && stopping >tol 

        
            iter=iter+1;

            as1    = u + c1*(z-wo)>0;
            as2    = u + c1*(z+wo)<0;
            S   = spdiags(as1+as2,0,m,m);
            NS  = I-S;

            as3 = u-b + c2*(z-wo)>0;
            as4 = u-a + c2*(z+wo)<0;
            C = spdiags(as3+as4,0,m,m);

           
            X2  = abs(u)<epsilon1;           
           
            XS = I + jo*spdiags(X2/epsilon1,0,m,m); 
            
            
            %----
            %ACT_MIX = ACTR;

            %    N e w t o n         D e r i v a t i v e 
            % -------------------------------------------------------------
            
            
            %      y                        phi         u                  z                         
            % -------------------------------------------------------------- 
            
             G=[  LAP                       O11     -bnodes(mesh.e,Npc,0)*XS      O10              ;...                        
                 -bnodes(mesh.e,M,0)        LAP       O10                         O10              ;...
                  O10'                      Int10     alpha*I                   I              ;... 
                  O10'                      O10'       NS+C                     -c1*S+c2*C     ];        
                  
            
            
           
             % Right hand side                    %quitar w
            % ---------------
            
           
            
            F1 = LAP*y - Npc*(u+jo*signeps(u,epsilon1));
            F1(DCnodes)=0;
            F2 = LAP*phi - bnodes(mesh.e,M,0)*(y-Yd);
            %F2(DCnodes)=0;
            F3 = alpha*u + Int10*phi + z ;
            F4 = u - max(0,u+c2*(z-wo)) - min(0,u+c2*(z+wo)) + max (0, (u-b) + c2*(z-wo)) + min (0, (u-a)+ c2*(z+wo));
            
            F=[F1;F2;F3;F4];
             
            % Asigning and Updating
            % ---------------------
            y_p_u_m = -G\F;

            u_old=u;  y_old=y;  phi_old=phi;  z_old=z; mu_old=mu;  
            
            dy   = y_p_u_m(1:k);           
            dphi = y_p_u_m(k+1:2*k);
            du   = y_p_u_m(2*k+1:2*k+m);
            dz   = y_p_u_m(2*k+(m+1):end);  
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
            C = (0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M00*u) + beta*sum(ar' .* (abs(u) > 1e-10));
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