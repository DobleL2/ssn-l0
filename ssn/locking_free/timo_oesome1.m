function [xx,uh,yh,pqh,Mu,Np]=timo_oesome1(tt,Nel)
% Parameters
% ----------

        t=tt; %thickness parameter
        %Nel=500;  %nmber of elements
        Np=2*(Nel-1); % number of internal nodes X 2
        h=1/Nel;      % size of the mesh
        xx=[0:h:1];   % discrete domain
        solow=[1:2:Np]; % index set for first state variable only
        nu=0.0001;      %L2 penalization
        eta=1e-5;        %L1 penalization
        lb=-0.034; % Lower bound constraint
        ub=0.034; % Upper bound constraint        % Primary source ()
        b=zeros(Np,1); % b is the right hand side
        b([1:2:Np])=h;%*sin(8*pi*xx(1:2:Np/2));%*exp(1+[h:h:1-h]);%*sin(pi*[h:h:1-h]');
        wd=sparse(Nel-1,1); % Desired state
        Od=sparse(Nel-1,1); % Desired state
        yd(solow)=wd; % Desired state
        yd([2:2:Np])=Od;
        
        
% Mass & Stiffness matrices (piecewise linear basis)
% --------------------------------------------------
         Sh=[];
        [Sh,Mh] = eigenbeamreducida(Nel,t); % Matriz de Masa y de rigidez para el problema de Timoshenko
        %Sh=Sh-((frecuencia)^2)*Mh;
        filcole1=[1 2 2*Nel+1 2*Nel+2]; % dirichlet w_1 theta_1 w_n theta_n nulas
        Sh(filcole1,:)=[];
        Sh(:,filcole1)=[];
        Mh(filcole1,:)=[];
        Mh(:,filcole1)=[];
        Mhw=Mh(solow,solow);
        Mu=h*speye(Nel,Nel); % Mass matrix (piecewise constant basis)
        
        % Projection Uh ---> Vh
        % Uh is piecewise constant
        i1=[1:2:Np];
        j1=[1:1:Nel-1];
        s1=ones(1,Np/2);
        i2=[1:2:Np];
        j2=[2:1:Nel];
        s2=ones(1,Np/2);
        %proj=sparse(i1,j1,s1,Np,Nel);%
        proj=sparse(i1,j1,s1,Np,Nel)+sparse(i2,j2,s2,Np,Nel);
        proj=(1/2)*proj;

        
%         iter=0; res=1;
%         uh=ones(Nel,1);
%         yh=sparse(Np,1);
%         pqh=sparse(Np,1);
% 
%         lam=sparse(Nel,1);
%         E=speye(Np,Np);
%         E(:,2:2:Np)=0;%E(:,2:2:Np)*(tt^2/12);
%         proj2=speye(Nel,Np/2);
%         spdiags(ones(Nel,1),-1,proj2);
        

% Inizialization
% --------------
        c1=1e-4; 
        gamma=1e10;%regularization parameter
        %C1=Sh\(h*proj*speye(Nel));
        %Br=h*proj*speye(Nel);
        %whos Br
        %for i=1:Nel
        %C1(:,i)=Sh\Br(:,i);
        %end
        %C=C1(solow,:);
        %B=(C1'*Mh*C1+nu*Mu)/2;
        whos Sh
        B=1./(proj'*Sh*proj);
        whos B proj
         Nel
        res=1;
        iter=0;
        f=[];
        
        %Init control
         
        uh=-h*ones(Nel,1); % piecewise constant control
        v=proj*uh; %piecewise linear control (with null control in theta)       
        
        
        
        while res >= 9e-6||iter<20%ter<30
                iter=iter+1
                y=(Sh)\(b+h*v);  
                wt=y(1:2:Np);
                Ot=y(2:2:Np);
                
                % Cost function value at uh
                %        1/2 || wt- wd||^2         +  nu * L2-norm             eta * L1-norm        
                % ________________________________    ________________    ________________________________
                fk=(0.5)*(wt)'*Mh(1:2:Np,1:2:Np)*wt + 0.5*nu*h*(uh'*uh)   + eta * h*ones(size(uh))'*abs(uh)
                f=[f,fk];
                % Adjoint state phi=(p,q)
                % -----------------------
                    b2=zeros(Np,1);
                    b2([1:2:Np])=(wt-wd);
                    b2([2:2:Np])=(t^2/12)*(Ot-Od);

                    phi = Sh \ (Mh*b2); 
                    pt=phi([1:2:Np]);   
                    qt=phi([2:2:Np]);  
                    %Qh=zeros(Np,1);
                    %Qh(1:2:Np)=pt;
                    %Qh(2:2:Np)=qt;
                    
                    
                % Pseudo-Gradient
                % ---------------
                
                     Gf = h*proj'*phi + nu*Mu*uh; % gradient of smooth component w.r.t.  vc = h*u (change of var)
                
                                     
                 % Descend direction
                 % -----------------
                         
                 
                 % Enriched sencond order contribution of L1  
                 % -----------------------------------------
                           Gamma_k = speye(Nel)*eta*gamma*h;    
                           for i =1:Nel
                               if gamma*abs(uh(i))>1
                                   Gamma_k(i,i) = 0;
                               end
                           end


                 % BFGS method
                 % -----------
                        if iter >= 2
                            s0=uh-uhprev;
                            %Phik=Phik1;
                            t0=B*s0;
                            r=Gf-Gfprev;
                            
                            % curv
                            % ----
                            curv=s0'*r;
                            if curv<=0 || abs(curv)<sqrt(eps)
                                B=B;
                            else
                                B=B-1/(s0'*t0)*kron(t0',t0)+1/(s0'*r)*kron(r',r);
                            end
                            %rho=1/(r'*s0);


                        end
                        
                    % Orthant direction
                    % -----------------
                    z=zeros(Nel,1);
                    for i=1:Nel
                        if abs(uh(i))>sqrt(eps)
                            z(i)=sign(uh(i));
                        else
                            if Gf(i)<-eta*h
                                z(i)=1;
                            elseif Gf(i)>eta*h
                                z(i)=-1;
                            else
                                z(i)=0;
                            end
                        end
                    end

                    GPhi=Gf+h*eta*z;
                    Act=find(z==0);
                    GPhi(Act)=0;
                    
                    
                    d=-(B + Gamma_k)\GPhi;
                    
                    
                 % Line-search
                 % -----------
                         alfa_min=0.0001;
                         alfa=1;
                         c1=1e-5;
                         vh=uh+alfa*d;
                         y=(Sh)\(b + h*proj*vh);
                         wth=y([1:2:Np]);
                         Oth=y([2:2:Np]);

                         vs=(0.5)*(wth)'*Mh(1:2:Np,1:2:Np)*wth + 0.5*nu*h*(vh'*vh)  + eta * h*ones(size(vh))'*abs(vh);

                         vs0=fk;

                         %count=0;
                         while (vs>vs0+c1*alfa*GPhi'*d)
                             alfa=(0.8)*alfa;
                             if alfa<alfa_min
                                 alfa=alfa_min;
                                 vh=uh+alfa*d;
                                 y=(Sh)\(b + h*proj*vh);
                                 wth=y([1:2:Np]);
                                 Oth=y([2:2:Np]);

                                 vs=(0.5)*(wth)'*Mh(1:2:Np,1:2:Np)*wth + 0.5*nu*h*(vh'*vh)  + eta * h*ones(size(vh))'*abs(vh);
                                 break;
                             end
                             vh=uh+alfa*d;
                             %count=count+1;
                             y=(Sh)\(b + h*proj*vh);
                             wth=y([1:2:Np]);
                             Oth=y([2:2:Np]);

                             vs=(0.5)*(wth)'*Mh(1:2:Np,1:2:Np)*wth + 0.5*nu*h*(vh'*vh)  + eta * h*ones(size(vh))'*abs(vh);
                         end
                       
                         
                   % Updating step
                   % -------------
                             uhprev=uh;
                             Gfprev=Gf;
                             uh=uh+alfa*d;
                             uh=max(min(uh,ub),lb);
                             for i=1:Nel
                                 if sign(uh(i))==sign(z(i))
                                     uh(i)=uh(i);
                                 else
                                     uh(i)=0;
                                 end
                             end
%         
                             v  = proj*uh;
                             res=norm(Gf)

        end
























        
