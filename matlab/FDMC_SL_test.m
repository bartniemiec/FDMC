function FDMC_SL_test(y_zad,time)

s_r = odpowiedzi_skokowe_lokalne(false);

Y_ZAD = y_zad.*ones(1,time);

% % test_regulacji_rozproszonej %

u=[];
h2 = [];
V1 = [];
V2 = [];
t = [];
T = 2;

D = 10000;
N = 4;
Nu = 1;

[Mp1, K1] = liczenie_parametrow(s_r(1:D,1), D,N,Nu,0.1);
[Mp2, K2] = liczenie_parametrow(s_r(1:D,2), D,N,Nu,0.1);
[Mp3, K3] = liczenie_parametrow(s_r(1:D,3), D,N,Nu,0.1);
[Mp4, K4] = liczenie_parametrow(s_r(1:D,4), D,N,Nu,0.1);
[Mp5, K5] = liczenie_parametrow(s_r(1:D,5), D,N,Nu,0.1);


Mp = {Mp1,Mp2,Mp3,Mp4,Mp5};
K = {K1,K2,K3,K4,K5};

E_FDMC = 0;
for k = 1:time
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k <= 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(u(k-400*(1/T)),12.5,V1(k-1),V2(k-1),T);
    end
    E_FDMC = E_FDMC + (h2(k)-y_zad)^2;

    u(k) = rozproszony_DMC(Mp,K,h2(k),u,y_zad,85,D,N,Nu);
    
end

plot(t,Y_ZAD)
hold on
plot(t,h2)


u=[];
h2 = [];
V1 = [];
V2 = [];
t = [];

D = 10000;
N = 4;
Nu = 1;
lambda = 0.1;

E_SL = 0;
for k = 1:time

t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k <= 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(u(k-400*(1/T)),12.5,V1(k-1),V2(k-1),T);
    end
    E_SL = E_SL + (h2(k)-y_zad)^2;

H2_prev = h2(k);
if H2_prev <= 2
    bardzo_male = 1;
    male = 0;
    srednie = 0;
    duze = 0;
    bardzo_duze = 0;
elseif H2_prev <= 5
    bardzo_male = (-1/(5-2))*H2_prev + 5/(5-2);
    male = (1/(5-2))*H2_prev - (2/(5-2));
    srednie = 0;
    duze = 0;
    bardzo_duze = 0;
elseif H2_prev <= 8
    bardzo_male = 0;
    male = 1;
    srednie = 0;
    duze = 0;
    bardzo_duze = 0;
elseif H2_prev <= 11
    bardzo_male = 0;
    male = (-1/(11-8))*H2_prev + 11/(11-8);
    srednie = (1/(11-8))*H2_prev - (8/(11-8));
    duze = 0;
    bardzo_duze = 0;
elseif H2_prev <= 17
    bardzo_male = 0;
    male = 0;
    srednie = 1;
    duze = 0;
    bardzo_duze = 0;
elseif H2_prev <= 22
    bardzo_male = 0;
    male = 0;
    srednie = (-1/(22-17))*H2_prev + 22/(22-17);
    duze = (1/(22-17))*H2_prev - (17/(22-17));
    bardzo_duze = 0;
elseif H2_prev <= 30
    bardzo_male = 0;
    male = 0;
    srednie = 0;
    duze = 1;
    bardzo_duze = 0;
elseif H2_prev <= 35
    bardzo_male = 0;
    male = 0;
    srednie = 0;
    duze = (-1/(35-30))*H2_prev + 35/(35-30);
    bardzo_duze = (1/(35-30))*H2_prev - (30/(35-30));
else
    bardzo_male = 0;
    male = 0;
    srednie = 0;
    duze = 0;
    bardzo_duze = 1; 
end

s_sl = [];
for t = 1:D
s_sl(i) = ...
(bardzo_male*s_r(t,1)+male*s_r(t,2)+srednie*s_r(t,3)...
+duze*s_r(t,4)+bardzo_duze*s_r(t,5))/...
(bardzo_male+male+srednie+duze+bardzo_duze);
end

[Mp,K] = liczenie_parametrow(s_sl,D,N,Nu,lambda);

u(k) = SL_DMC(Mp,K,h2(k),u,y_zad,85,D,N,Nu);
end

plot(t,h2);
hold off
xlabel('t')
ylabel('h_2')
axis([0 time 14 35])
legend('h_{2zad}','FDMC','FDMC\_SL')

disp(E_FDMC);
disp(E_SL);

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