function FDMC_test(y_zad, zaklocenie, time)

s_r = odpowiedzi_skokowe_lokalne(false);

s = [];
V1 = [];
V2 = [];
t = [];
T = 2;


for k = 1:3500
    t(k) = k*T;
    if k == 1
    [s(k), V1(k), V2(k)] = model_liniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T,85,12.5,14.0625);
    elseif k < 400*(1/T)
    [s(k), V1(k), V2(k)]  = model_liniowy(90,12.5,V1(k-1),V2(k-1),T,85,12.5,14.0625);
    else
    [s(k), V1(k), V2(k)]  = model_liniowy(90,12.5,V1(k-1),V2(k-1),T,85,12.5,14.0625);
    end
    s(k) = (s(k)-14.0625)/5;
end
figure(1)
plot(t,s)


% test zwykłej regulacji %

u=[];
h2 = [];
V1 = [];
V2 = [];
t = [];
T = 2;



D = 2500;
N = 5;
Nu = 1;
lambda = 0.1;

[Mp, K] = liczenie_parametrow(s,D,N,Nu,lambda);

for k = 1:time
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k <= 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(u(k-400*(1/T)),zaklocenie,V1(k-1),V2(k-1),T);
    end

    u(k) = DMC(Mp,K,h2(k),u,y_zad,85,D,N,Nu);
    
end

Y_ZAD = y_zad.*ones(1,time);
figure(2)
plot(t,h2)
hold on
 
% % test_regulacji_rozproszonej %

u=[];
h2 = [];
V1 = [];
V2 = [];
t = [];
T = 2;

D = 10000;
N = 3;
Nu = 1;

[Mp1, K1] = liczenie_parametrow(s_r(1:D,1), D,N,Nu,0.05);
[Mp2, K2] = liczenie_parametrow(s_r(1:D,2), D,N,Nu,0.05);
[Mp3, K3] = liczenie_parametrow(s_r(1:D,3), D,N,Nu,0.05);
[Mp4, K4] = liczenie_parametrow(s_r(1:D,4), D,N,Nu,0.1);
[Mp5, K5] = liczenie_parametrow(s_r(1:D,5), D,N,Nu,0.3);


Mp = {Mp1,Mp2,Mp3,Mp4,Mp5};
K = {K1,K2,K3,K4,K5};

for k = 1:time
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k <= 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(u(k-400*(1/T)),zaklocenie,V1(k-1),V2(k-1),T);
    end

    u(k) = rozproszony_DMC(Mp,K,h2(k),u,y_zad,85,D,N,Nu);
    
end
plot(t,Y_ZAD)
plot(t,h2)
hold off
xlabel('t')
ylabel('h_2')
axis([0 time 0 50])
legend('h_2','h_{2zad}','h_2 rozmyty')


function [Mp,K] = liczenie_parametrow(s,D,N,Nu,lambda)
% M matrix
M = zeros(N,Nu);
for i = 1:Nu
for j = i:N
    M(j,i) = s(j-i+1);
end
end

% Mp matrix
Mp = zeros(N,D-1);
for i = 1:D-1
for j = 1:N
    if j+i <= D
        Mp(j,i) = s(j+i)-s(i);
    else
        Mp(j,i) = s(D) - s(i);
    end
end
end

% K matrix
K = ((M'*M+lambda*eye(Nu))^(-1))*M';

end

end