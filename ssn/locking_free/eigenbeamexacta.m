
function [Kh,Mh]=eigenbeamexacta(N,t)
%%%%%%%%%%%%% Programa mediante el cual se tienen los autovalores del %%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%% problema de viga, utilizando integración exacta en el corte y en la masa. %%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%% Constantes del problema %%%%%%%%%%%%%%%%%%%%%%%%

E=2.1e11;                  %% Modulo de Young 
nu=0.3;                    %% Coeficiente de Poisson
k=5/6;                     %% Factor de correción, usalmente tomado como 5/6     
rho=7800;                  %% Densidad de masa 
kappa=(k*E)/(2*(1+nu));    %% Módulo de Corte.

    
E=2.1e11;                  %% Modulo de Young 
nu=0.3;                    %% Coeficiente de Poisson
k=5/6;                     %% Factor de correción, usalmente tomado como 5/6     
rho=7800;                  %% Densidad de masa 
kappa=(k*E)/(2*(1+nu));    %% Módulo de Corte.

h=1/N;                      %% Espaciamiento de la malla, la cual se supondrá uniforme

L=1;                     %% Largo de viga
a=0;
b=L;

%% Variables de entrada.
%t=1;                 %% Ancho de viga 
%N=100;                   %% Número de Elementos 

h=b/N;                   %% Espaciamiento de la malla, la cual se supondrá uniforme

%% Creación de los nodos de la malla

for i=1:N+1
    xx(i)=(i-1)*h;
end

%% Puntos de Gauss

x(1)=(3-sqrt(3))/6;
x(2)=(3+sqrt(3))/6;
ngauss=2;

%% Creacion de techo en elemento de referencia [0 , 1]

for i=1:ngauss
p0(i)=x(i);   
p1(i)=1-x(i); 
end
dp0=1;
dp1=-1;

%% Definición de matrices auxiliares en el MEF

%N=[p0 p1];
DN=zeros(2,2,ngauss);
NN=zeros(2,4,ngauss);
DNN=zeros(2,4,ngauss);
C=zeros(2,4,ngauss);
DN=[dp0 dp1];
DNN=[dp0 dp1 0 0 ; 0 0 dp0 dp1];

for i=1:ngauss
NN(:,:,i)=[p0(i) p1(i) 0 0 ; 0 0 p0(i) p1(i)];
C(:,:,i)=[DNN(1:2,1:2) NN(1:2,3:4,i)];
end

paso=[1 3 2 4];
aux=[1/h -1];

%% Definción de las matrices de corte, flexión , masa y lado derecho.

Kh=sparse(2*N+2,2*N+2);
KFh=sparse(2*N+2,2*N+2);
KCh=sparse(2*N+2,2*N+2);
Mh=sparse(2*N+2,2*N+2);

for i=1:N
KFloc=1/h.*[zeros(2,4);zeros(2,2) DN'*DN];    %% Matriz local de Flexión.
KCloc=zeros(4,4);                             %% Matriz local de Corte.    
Mloc=zeros(4,4);                              %% Matriz local de Masa.      
for j=1:ngauss                                %% Integración Gaussiana en el corte.
%KCloc=KCloc+h*C(:,:,j)'*aux'*aux*C(:,:,j)/2; 
%Mloc=Mloc+NN(:,:,j)'*[rho*t 0; 0 rho*t^3/12]*NN(:,:,j)*h/2;
KCloc=KCloc+h*C(:,:,j)'*aux'*aux*C(:,:,j)/2; 
Mloc=Mloc+NN(:,:,j)'*[1 0; 0 t^2/12]*NN(:,:,j)*h/2;
end
Mloc;
%K=(E*t^3/12.*KFloc)+(kappa*t.*KCloc);      
K=(1/12.*KFloc)+(1/t^2.*KCloc);      
index=[2*i-1 2*i 2*(i+1)-1 2*(i+1)];
Kh(index,index)=Kh(index,index)+K(paso,paso);
Mh(index,index)=Mh(index,index)+Mloc(paso,paso);
end 

 