%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%            CASO 1: ROBOT ANTROPOMÓRFICO (6 GDL)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Limpieza de pantalla
clear all
close all
clc

%Declaración de variables simbólicas
syms th1(t) th2(t) th3(t) th4(t) th5(t) th6(t) t l1 l2 l3 l4 l5 l6

%Configuración del robot, 0 para junta rotacional, 1 para junta prismática
RP=[0 0 0 0 0 0];

%Creamos el vector de coordenadas articulares
Q= [th1, th2, th3, th4, th5, th6];

%Creamos el vector de velocidades generalizadas
Qp= diff(Q, t);

%Número de grado de libertad del robot
GDL= size(RP,2);
GDL_str= num2str(GDL);

%Articulación 1 
P(:,:,1)= [0; 0; l1];
R(:,:,1)= [0, -sin(th1), cos(th1); 
           0,  cos(th1), sin(th1); 
          -1,         0,        0];

%Articulación 2 
P(:,:,2)= [-l2*sin(th2); -l2*cos(th2); 0];
R(:,:,2)= [1, 0, 0; 
           0, 1, 0; 
           0, 0, 1];

%Articulación 3 
P(:,:,3)= [-l3*sin(th3); l3*cos(th3); 0];
R(:,:,3)= [sin(th3),  0, -cos(th3); 
          -cos(th3),  0, -sin(th3); 
                  0,  1,        0];

%Articulación 4 
P(:,:,4)= [0; 0; l4];
R(:,:,4)= [cos(th4),  0, -sin(th4); 
           sin(th4),  0,  cos(th4); 
                  0, -1,         0];

%Articulación 5 
P(:,:,5)= [0; 0; l5];
R(:,:,5)= [cos(th5),  0,  sin(th5); 
           sin(th5),  0, -cos(th5); 
                  0,  1,         0];

%Articulación 6 
P(:,:,6)= [0; 0; l6];
R(:,:,6)= [cos(th6), -sin(th6), 0; 
           sin(th6),  cos(th6), 0; 
                  0,         0, 1];

%Creamos un vector de ceros
Vector_Zeros= zeros(1, 3);

%Inicializamos las matrices de transformación Homogénea locales
A(:,:,GDL)=simplify([R(:,:,GDL) P(:,:,GDL); Vector_Zeros 1]);
%Inicializamos las matrices de transformación Homogénea globales
T(:,:,GDL)=simplify([R(:,:,GDL) P(:,:,GDL); Vector_Zeros 1]);
%Inicializamos las posiciones vistas desde el marco de referencia inercial
PO(:,:,GDL)= P(:,:,GDL); 
%Inicializamos las matrices de rotación vistas desde el marco de referencia inercial
RO(:,:,GDL)= R(:,:,GDL); 

for i = 1:GDL
    i_str= num2str(i);
    A(:,:,i)=simplify([R(:,:,i) P(:,:,i); Vector_Zeros 1]);

    %Globales
    try
       T(:,:,i)= T(:,:,i-1)*A(:,:,i);
    catch
       T(:,:,i)= A(:,:,i);
    end
    T(:,:,i)= simplify(T(:,:,i));

    RO(:,:,i)= T(1:3,1:3,i);
    PO(:,:,i)= T(1:3,4,i);
end

%Calculamos el jacobiano lineal de forma diferencial (6 variables)
Jv11= functionalDerivative(PO(1,1,GDL), th1);
Jv12= functionalDerivative(PO(1,1,GDL), th2);
Jv13= functionalDerivative(PO(1,1,GDL), th3);
Jv14= functionalDerivative(PO(1,1,GDL), th4);
Jv15= functionalDerivative(PO(1,1,GDL), th5);
Jv16= functionalDerivative(PO(1,1,GDL), th6);

Jv21= functionalDerivative(PO(2,1,GDL), th1);
Jv22= functionalDerivative(PO(2,1,GDL), th2);
Jv23= functionalDerivative(PO(2,1,GDL), th3);
Jv24= functionalDerivative(PO(2,1,GDL), th4);
Jv25= functionalDerivative(PO(2,1,GDL), th5);
Jv26= functionalDerivative(PO(2,1,GDL), th6);

Jv31= functionalDerivative(PO(3,1,GDL), th1);
Jv32= functionalDerivative(PO(3,1,GDL), th2);
Jv33= functionalDerivative(PO(3,1,GDL), th3);
Jv34= functionalDerivative(PO(3,1,GDL), th4);
Jv35= functionalDerivative(PO(3,1,GDL), th5);
Jv36= functionalDerivative(PO(3,1,GDL), th6);

%Creamos la matríz del Jacobiano lineal
jv_d=simplify([Jv11 Jv12 Jv13 Jv14 Jv15 Jv16;
               Jv21 Jv22 Jv23 Jv24 Jv25 Jv26;
               Jv31 Jv32 Jv33 Jv34 Jv35 Jv36]);

%Calculamos el jacobiano analítico
Jv_a(:,GDL)=PO(:,:,GDL);
Jw_a(:,GDL)=PO(:,:,GDL);

for k= 1:GDL
    if RP(k)==0 
       %Para las juntas de revolución
        try
            Jv_a(:,k)= cross(RO(:,3,k-1), PO(:,:,GDL)-PO(:,:,k-1));
            Jw_a(:,k)= RO(:,3,k-1);
        catch
            Jv_a(:,k)= cross([0,0,1], PO(:,:,GDL));
            Jw_a(:,k)=[0,0,1];
         end
     else
         %Para las juntas prismáticas
        try
            Jv_a(:,k)= RO(:,3,k-1);
        catch
            Jv_a(:,k)=[0,0,1];
        end
            Jw_a(:,k)=[0,0,0];
     end
 end    

Jv_a= simplify (Jv_a);
Jw_a= simplify (Jw_a);

disp('--- RESULTADOS ANTROPOMÓRFICO ---');
disp('Velocidad lineal obtenida mediante el Jacobiano analítico');
V_antro=simplify (Jv_a*Qp');
pretty(V_antro);
disp('Velocidad angular obtenida mediante el Jacobiano analítico');
W_antro=simplify (Jw_a*Qp');
pretty(W_antro);

disp('Presiona ENTER para continuar con el Robot Cartesiano...');
pause;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%            CASO 2: ROBOT CARTESIANO (4 GDL)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all
clc

%Declaración de variables simbólicas
syms L1(t) L2(t) L3(t) th4(t) t 

%Configuración del robot, 0 para rotacional, 1 para prismática
RP=[1 1 1 0];

%Creamos el vector de coordenadas articulares
Q= [L1, L2, L3, th4];

%Creamos el vector de velocidades generalizadas
Qp= diff(Q, t);

%Número de grado de libertad del robot
GDL= size(RP,2);
GDL_str= num2str(GDL);

%Articulación 1 
 
P(:,:,1) = sym([L1; 0; 0]);
R(:,:,1) = sym([1,  0,  0; 
                0,  0,  1; 
                0, -1,  0]);

%Articulación 2 
P(:,:,2) = [0; L2; 0];
R(:,:,2) = [0, 0, 1; 
            0, 1, 0; 
           -1, 0, 0];

%Articulación 3 
P(:,:,3) = [0; 0; L3];
R(:,:,3) = [1, 0, 0; 
            0, 1, 0; 
            0, 0, 1];

%Articulación 4 
P(:,:,4) = [0; 0; 0];
R(:,:,4) = [cos(th4), -sin(th4), 0; 
            sin(th4),  cos(th4), 0; 
                   0,         0, 1];

%Creamos un vector de ceros
Vector_Zeros= zeros(1, 3);

A(:,:,GDL)=simplify([R(:,:,GDL) P(:,:,GDL); Vector_Zeros 1]);
T(:,:,GDL)=simplify([R(:,:,GDL) P(:,:,GDL); Vector_Zeros 1]);
PO(:,:,GDL)= P(:,:,GDL); 
RO(:,:,GDL)= R(:,:,GDL); 

for i = 1:GDL
    i_str= num2str(i);
    A(:,:,i)=simplify([R(:,:,i) P(:,:,i); Vector_Zeros 1]);

    try
       T(:,:,i)= T(:,:,i-1)*A(:,:,i);
    catch
       T(:,:,i)= A(:,:,i);
    end
    T(:,:,i)= simplify(T(:,:,i));

    RO(:,:,i)= T(1:3,1:3,i);
    PO(:,:,i)= T(1:3,4,i);
end

%Calculamos el jacobiano lineal de forma diferencial (4 variables)
Jv11= functionalDerivative(PO(1,1,GDL), L1);
Jv12= functionalDerivative(PO(1,1,GDL), L2);
Jv13= functionalDerivative(PO(1,1,GDL), L3);
Jv14= functionalDerivative(PO(1,1,GDL), th4);

Jv21= functionalDerivative(PO(2,1,GDL), L1);
Jv22= functionalDerivative(PO(2,1,GDL), L2);
Jv23= functionalDerivative(PO(2,1,GDL), L3);
Jv24= functionalDerivative(PO(2,1,GDL), th4);

Jv31= functionalDerivative(PO(3,1,GDL), L1);
Jv32= functionalDerivative(PO(3,1,GDL), L2);
Jv33= functionalDerivative(PO(3,1,GDL), L3);
Jv34= functionalDerivative(PO(3,1,GDL), th4);

%Creamos la matríz del Jacobiano lineal
jv_d=simplify([Jv11 Jv12 Jv13 Jv14;
               Jv21 Jv22 Jv23 Jv24;
               Jv31 Jv32 Jv33 Jv34]);

%Calculamos el jacobiano analítico
Jv_a(:,GDL)=PO(:,:,GDL);
Jw_a(:,GDL)=PO(:,:,GDL);

for k= 1:GDL
    if RP(k)==0 
        try
            Jv_a(:,k)= cross(RO(:,3,k-1), PO(:,:,GDL)-PO(:,:,k-1));
            Jw_a(:,k)= RO(:,3,k-1);
        catch
            Jv_a(:,k)= cross([0,0,1], PO(:,:,GDL));
            Jw_a(:,k)=[0,0,1];
         end
     else
        try
            Jv_a(:,k)= RO(:,3,k-1);
        catch
            Jv_a(:,k)=[0,0,1];
        end
            Jw_a(:,k)=[0,0,0];
     end
 end    

Jv_a= simplify (Jv_a);
Jw_a= simplify (Jw_a);

disp('--- RESULTADOS CARTESIANO ---');
disp('Velocidad lineal obtenida mediante el Jacobiano analítico');
V_cart=simplify (Jv_a*Qp');
pretty(V_cart);
disp('Velocidad angular obtenida mediante el Jacobiano analítico');
W_cart=simplify (Jw_a*Qp');
pretty(W_cart);