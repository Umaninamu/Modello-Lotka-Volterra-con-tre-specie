%LOTKA-VOLTERRA 3 SPECIE in una dimensione
clear;
close all;
fattore = 20; %=1,=10,=20 NON ESAGERARE
L = 1*fattore; %Lunghezza intervallo spaziale
T = 1*fattore; %Lunghezza intervallo temporale

maxk = 10000*fattore; % Numero passi temporali
dt = T / maxk;
nx = 50*fattore; % Numero passi spaziali
dx = L / nx;

au = 1; %Parametro di crescita di u naturale
bu = 0.8; %Parametro di morte di u mangiato da v
cu = 0; %Parametro di morte di u mangiato da w
Cu = 1; %Parametro di competitività di u
av = -1; %Parametro di morte di v naturale (Mettere negativo per avere parametro di crescita)
bv = 0.7; %Parametro di crescita di v mangiando u
cv = 0.2; %Parametro di morte di v mangiato da w
Cv = 1; %Parametro di competitività di v
aw = -1; %Parametro di morte di w naturale (Mettere negativo per avere parametro di crescita)
bw = 0; %Parametro di crescita di w mangiando u
cw = 0.5; %Parametro di crescita di w mangiando v
Cw = 1; %Parametro di competitività di w

nu = dt / (dx * dx);

Du = 0.5; % Parametro di diffusione di u
Dv = 1; % Parametro di diffusione di v
Dw = 0.3; % Parametro di diffusione di w

% Distribuzioni iniziali
x = zeros(nx + 1, 1); %nodi spaziali
u = zeros(nx + 1, maxk + 1);
v = zeros(nx + 1, maxk + 1);
w = zeros(nx + 1, maxk + 1);
for j = 1:nx+1
    x(j) =(j-1)*dx;
    
    k = 50; % parametro nella distribuzione iniziale
    %u(j,1) = 0.8; 
    u(j,1) = 1+sin(pi*x(j));
    %u(j,1) = 0.8*exp(-k*((7*x(j)-0.2))^2);
    %u(j,1) = 0;

    v(j,1) = 0.3; 
    %v(j,1) = 1+0.25+0.5*sin(pi*x(j));
    %v(j,1) = 0.3*exp(-k*((5*x(j)-0.7))^2);
    %v(j,1) = 0;

    %w(j,1) = 0.3;
    %w(j,1) = 1+0.2 + sin(pi/2*x(j));
    w(j,1) = 1.1*exp(-k*((x(j)-0.8))^2);
    %w(j,1) = 0;
    
end
% Metodo Eulero e Differenze Finite    Espliciti
for n = 1: maxk
    j = 1;
    u(j, n + 1) = Du * nu * (u(j, n) + u(j + 1, n) - 2 * u(j, n)) + dt * (u(j, n)) * (au - Cu * u(j, n) - bu * v(j, n) - cu * w(j, n)) + u(j, n);
    v(j, n + 1) = Dv * nu * (v(j, n) + v(j + 1, n) - 2 * v(j, n)) + dt * (v(j, n)) * (- av + bv * u(j, n) - Cv * v(j, n) - cv * w(j, n)) + v(j, n);
    w(j, n + 1) = Dw * nu * (w(j, n) + w(j + 1, n) - 2 * w(j, n)) + dt * (w(j, n)) * (- aw + bw * u(j, n) - Cw * w(j, n) + cw * v(j, n)) + w(j, n);
    for j = 2: nx
        u(j, n + 1) = Du * nu * (u(j - 1, n) + u(j + 1, n) - 2 * u(j, n)) + dt * (u(j, n)) * (au - Cu * u(j, n) - bu * v(j, n) - cu * w(j, n)) + u(j, n);
        v(j, n + 1) = Dv * nu * (v(j - 1, n) + v(j + 1, n) - 2 * v(j, n)) + dt * (v(j, n)) * (- av + bv * u(j, n) - Cv * v(j, n) - cv * w(j, n)) + v(j, n);
        w(j, n + 1) = Dw * nu * (w(j - 1, n) + w(j + 1, n) - 2 * w(j, n)) + dt * (w(j, n)) * (- aw + bw * u(j, n) - Cw * w(j, n) + cw * v(j, n)) + w(j, n);
    end
    j = nx + 1;
    u(j, n + 1) = Du * nu * (u(j, n) + u(j - 1, n) - 2 * u(j, n)) + dt * (u(j, n)) * (au - Cu * u(j, n) - bu * v(j, n) - cu * w(j, n)) + u(j, n);
    v(j, n + 1) = Dv * nu * (v(j, n) + v(j - 1, n) - 2 * v(j, n)) + dt * (v(j, n)) * (- av + bv * u(j, n) - Cv * v(j, n) - cv * w(j, n)) + v(j, n);
    w(j, n + 1) = Dw * nu * (w(j, n) + w(j - 1, n) - 2 * w(j, n)) + dt * (w(j, n)) * (- aw + bw * u(j, n) - Cw * w(j, n) + cw * v(j, n)) + w(j, n);
end

%Grafici
t = 0: dt: T;

%Distrubuzioni ai tempi 0 0.03 0.1 1
figure(1);
plot(x, u(:, 1), '-', x, u(:, 300*fattore), '--', x, u(:, 1000*fattore), ':', x, u(: ,10000*fattore), '-.');
title('Distribuzione delle prede u a vari tempi')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
axis([0 20 0 2])
xlabel('X')
ylabel('u')

figure(2);
plot(x, v(:, 1), '-', x, v(:, 300*fattore), '--', x, v(:, 1000*fattore), ':', x, v(:, 10000*fattore), '-.');
title('Distribuzione dei predatori v a vari tempi')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
axis([0 20 0 2])
xlabel('X')
ylabel('v')

figure(7);
plot(x, w(:, 1), '-', x, w(:, 300*fattore), '--', x, w(:, 1000*fattore), ':', x, w(:, 10000*fattore), '-.');
title('Distribuzione dei superpredatori w a vari tempi')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
axis([0 20 0 2])
xlabel('X')
ylabel('w')

%Distrubuzioni negli spazi 0 0.2 0.5 1
figure(5);
plot(t, u(1, :), '-', t, u(10*fattore, :), '--', t, u(25*fattore, :), ':', t, u(50*fattore, :), '-.');
title('Distribuzione delle prede u in vari spazi')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
axis([0 20 0 2])
xlabel('T')
ylabel('u')

figure(6);
plot(t, v(1, :), '-', t, v(10*fattore, :), '--', t, v(25*fattore, :), ':', t, v(50*fattore, :), '-.');
title('Distribuzione dei predatori v in vari spazi')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
axis([0 20 0 2])
xlabel('T')
ylabel('v')

figure(8);
plot(t, w(1, :), '-', t, w(10*fattore, :), '--', t, w(25*fattore, :), ':', t, w(50*fattore, :), '-.');
title('Distribuzione dei superpredatori w in vari spazi')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
axis([0 20 0 2])
xlabel('T')
ylabel('w')


%Piani nei tempi 0 0.03 0.1 1
figure(3);
plot(u(:, 1), v(:, 1), '-', u(:, 300*fattore), v(:, 300*fattore), '--', u(:, 1000*fattore), v(:, 1000*fattore), ':', u(:, 10000*fattore), v(:, 10000*fattore), '-.');
title('Piano delle fasi di u e v nello spazio')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
%axis([0 1.5 0 1.5])
axis([0 2 0 2 0 2])
xlabel('u')
ylabel('v')

figure(9);
plot(u(:, 1), w(:, 1), '-', u(:, 300*fattore), w(:, 300*fattore), '--', u(:, 1000*fattore), w(:, 1000*fattore), ':', u(:, 10000*fattore), w(:, 10000*fattore), '-.');
title('Piano delle fasi di u e w nello spazio')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
%axis([0 1.5 0 1.5])
axis([0 2 0 2 0 2])
xlabel('u')
ylabel('w')

figure(10);
plot(v(:, 1), w(:, 1), '-', v(:, 300*fattore), w(:, 300*fattore), '--', v(:, 1000*fattore), w(:, 1000*fattore), ':', v(:, 10000*fattore), w(:, 10000*fattore), '-.');
title('Piano delle fasi di v e w nello spazio')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
%axis([0 1.5 0 1.5])
axis([0 2 0 2 0 2])
xlabel('v')
ylabel('w')

%Piani negli spazi 0 0.2 0.5 1
figure(4);
plot(u(1, :), v(1, :), '-', u(10*fattore, :), v(10*fattore, :), '--', u(25*fattore, :), v(25*fattore, :), ':', u(50*fattore, :), v(50*fattore, :), '-.');
title('Piano delle fasi di u e v nel tempo')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
%axis([0 1.5 0 1.5])
axis([0 2 0 2 0 2])
xlabel('u')
ylabel('v')

figure(11);
plot(u(1, :), w(1, :), '-', u(10*fattore, :), w(10*fattore, :), '--', u(25*fattore, :), w(25*fattore, :), ':', u(50*fattore, :), w(50*fattore, :), '-.');
title('Piano delle fasi di u e w nel tempo')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
%axis([0 1.5 0 1.5])
axis([0 2 0 2 0 2])
xlabel('u')
ylabel('w')

figure(12);
plot(v(1, :), w(1, :), '-', v(10*fattore, :), w(10*fattore, :), '--', v(25*fattore, :), w(25*fattore, :), ':', v(50*fattore, :), w(50*fattore, :), '-.');
title('Piano delle fasi di v e w nel tempo')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
%axis([0 1.5 0 1.5])
axis([0 2 0 2 0 2])
xlabel('v')
ylabel('w')

%Spazio
figure(14);
plot3(u(:, 1), v(:, 1), w(:, 1*fattore), '-', u(:, 300*fattore), v(:, 300*fattore), w(:, 300*fattore), '--', u(:, 1000*fattore), v(:, 1000*fattore), w(:, 1000*fattore), ':', u(:, 10000*fattore), v(:, 10000*fattore), w(:, 10000*fattore), '-.');
title('Spazio delle popolazioni di u, v e w nello spazio')
legend(['t=',num2str(0*fattore)], ['t=',num2str(0.03*fattore)], ['t=',num2str(0.1*fattore)], ['t=',num2str(1*fattore)])
%axis([0 1.5 0 1.5 0 1.5])
%axis([0 2 0 2 0 2])
xlabel('u')
ylabel('v')
zlabel('w')

figure(13);
plot3(u(1, :), v(1, :), w(1, :), '-', u(10*fattore, :), v(10*fattore, :), w(10*fattore, :), '--', u(25*fattore, :), v(25*fattore, :), w(25*fattore, :), ':', u(50*fattore, :), v(50*fattore, :), w(50*fattore, :), '-.');
title('Spazio delle popolazioni di u, v e w nel tempo')
legend(['x=',num2str(0*fattore)], ['x=',num2str(0.2*fattore)], ['x=',num2str(0.5*fattore)], ['x=',num2str(1*fattore)])
%axis([0 1.5 0 1.5 0 1.5])
%axis([0 2 0 2 0 2])
xlabel('u')
ylabel('v')
zlabel('w')

%Spazio video

for i = 1: 20*fattore: length(t)
    figure(15)
    plot3(u(:, i), v(:, i), w(:, i));
    title('Spazio delle popolazioni di u, v e w nello spazio al variare del tempo')
    %axis([0 1.5 0 1.5 0 1.5])
    axis([0 2 0 2 0 2])
    xlabel('u')
    ylabel('v')
    zlabel('w')
    drawnow
end


for i = 1:fattore:nx + 1
    figure(16)
    plot3(u(i, :), v(i, :), w(i, :));
    title('Spazio delle popolazioni di u, v e w nel tempo al variare dello spazio')
    %axis([0 1.5 0 1.5 0 1.5])
    axis([0 2 0 2 0 2])
    xlabel('u')
    ylabel('v')
    zlabel('w')
    drawnow
    pause(0.05)
end