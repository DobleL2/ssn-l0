function [Kh,Mh]=eigenbeamreducida(N,t)

%%%%%%%%%%%%% Programa mediante el cual obtenermos las matrices de rigidez y corte %%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%% para el problema de viga, utilizando integración reducida en el corte. %%%%%%%%%%%%%%%%%% 

%%%%%%%%%%%%%%%%%%%%%%%%% Constantes del problema %%%%%%%%%%%%%%%%%%%%%%%%

E=1.44e9;                  %% Modulo de Young 
nu=0.35;                    %% Coeficiente de Poisson
k=5/6;                     %% Factor de correción, usalmente tomado como 5/6     
rho=7700;                  %% Densidad de masa 
kappa=(k*E)/(2*(1+nu));    %% Módulo de Corte.

% E=2.1e11;                  %% Modulo de Young 
% nu=0.3;                    %% Coeficiente de Poisson
% k=5/6;                     %% Factor de correción, usalmente tomado como 5/6     
% rho=7800;                  %% Densidad de masa 
% kappa=(k*E)/(2*(1+nu));    %% Módulo de Corte.


h=1/N;                      %% Espaciamiento de la malla, la cual se supondrá uniforme

%% Creacion de techo en elemento de referencia [0 , 1]

x=0.5;
p0=x;   
p1=1-x; 
dp0=1;
dp1=-1;

%% Definición de matrices auxiliares en el MEF
       
%N=[p0 p1];
DN=[dp0 dp1]; 
NN=[p0 p1 0 0 ; 0 0 p0 p1];
DNN=[dp0 dp1 0 0 ; 0 0 dp0 dp1];
C=[DNN(1:2,1:2) NN(1:2,3:4)];
paso=[1 3 2 4];
aux=[1/h -1];

%% Definción de las matrices de corte, flexión , masa y lado derecho.

Kh=sparse(2*N+2,2*N+2);
KFh=sparse(2*N+2,2*N+2);
KCh=sparse(2*N+2,2*N+2);
Mh=sparse(2*N+2,2*N+2);
        
for i=1:N
  KFloc=1/h.*[zeros(2,4);zeros(2,2) DN'*DN];
  KCloc=h*C'*aux'*aux*C;
%   Mloc=NN'*[rho*t 0; 0 rho*t^3/12]*NN*h;
%   K=(E*t^3/12.*KFloc)+(kappa*t.*KCloc);       
  Mloc=NN'*[1 0; 0 t^2/12]*NN*h;
  K=(1/12.*KFloc)+(1/t^2.*KCloc);       
  index=[2*i-1 2*i 2*(i+1)-1 2*(i+1)];
  Kh(index,index)=Kh(index,index)+K(paso,paso);
  Mh(index,index)=Mh(index,index)+Mloc(paso,paso);
end 
       
