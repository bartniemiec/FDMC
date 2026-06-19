function [h2, V1, V2] = poprawiony_model_rozproszony_5(F1_in_kT_prev,Fd_prev,V1_prev,V2_prev,T)

% stałe %
A2 = 410;
C1 = 0.85;
alpha1 = 22;
alpha2 = 26;

F1_prev = F1_in_kT_prev;
H2_prev = V2_prev/A2;


% punkt pracy dla zbioru "bardzo małego" wyjścia %
F01_bardzo_maly = 20;
F0D_bardzo_maly = 12.5;
H02_bardzo_maly = 1.5625;

% punkt pracy dla zbioru "małego" wyjścia %
F01_maly = 50;
F0D_maly = 12.5;
H02_maly = 5.778476331361418;

% punkt pracy dla zbioru "średniego" wyjścia %
F01_sredni = 85;
F0D_sredni = 12.5;
H02_sredni = 14.0625;

% punkt pracy dla zbioru "dużego" wyjścia %
F01_duzy = 120;
F0D_duzy = 12.5;
H02_duzy = 25.941789499702570;

% punkt pracy dla zbioru "bardzo dużego" wyjścia %
F01_bardzo_duzy = 150;
F0D_bardzo_duzy = 12.5;
H02_bardzo_duzy = 39.062499999995640;



% obliczenie punktu linearyzacji dla zbiorów rozmytych %
V01_bardzo_maly = C1*((F01_bardzo_maly+F0D_bardzo_maly)/alpha1)^6;
V02_bardzo_maly = H02_bardzo_maly*A2;

V01_maly = C1*((F01_maly+F0D_maly)/alpha1)^6;
V02_maly = H02_maly*A2;

V01_sredni = C1*((F01_sredni+F0D_sredni)/alpha1)^6;
V02_sredni = H02_sredni*A2;

V01_duzy = C1*((F01_duzy+F0D_duzy)/alpha1)^6;
V02_duzy = H02_duzy*A2;

V01_bardzo_duzy = C1*((F01_bardzo_duzy+F0D_bardzo_duzy)/alpha1)^6;
V02_bardzo_duzy = H02_bardzo_duzy*A2;


% obliczenie przynależności do zbiorów rozmytych %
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


% model bardzo małego wejścia %
V1_bardzo_maly = V1_prev-alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_bardzo_maly,6)^5)*(V1_prev-V01_bardzo_maly)+nthroot(V01_bardzo_maly,6))...
    + T*F1_prev + T*Fd_prev;
V2_bardzo_maly = alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_bardzo_maly,6)^5)*(V1_prev-V01_bardzo_maly)+nthroot(V01_bardzo_maly,6))...
    - alpha2*T*sqrt(1/A2)*((1/2)*sqrt(1/V02_bardzo_maly)*(V2_prev-V02_bardzo_maly)+sqrt(V02_bardzo_maly))+V2_prev;
h2_bardzo_maly = V2_bardzo_maly/A2;

% model małego wejścia %
V1_maly = V1_prev-alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_maly,6)^5)*(V1_prev-V01_maly)+nthroot(V01_maly,6))...
    + T*F1_prev + T*Fd_prev;
V2_maly = alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_maly,6)^5)*(V1_prev-V01_maly)+nthroot(V01_maly,6))...
    - alpha2*T*sqrt(1/A2)*((1/2)*sqrt(1/V02_maly)*(V2_prev-V02_maly)+sqrt(V02_maly))+V2_prev;
h2_maly = V2_maly/A2;

% model średniego wejścia %
V1_sredni = V1_prev-alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_sredni,6)^5)*(V1_prev-V01_sredni)+nthroot(V01_sredni,6))...
    + T*F1_prev + T*Fd_prev;
V2_sredni = alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_sredni,6)^5)*(V1_prev-V01_sredni)+nthroot(V01_sredni,6))...
    - alpha2*T*sqrt(1/A2)*((1/2)*sqrt(1/V02_sredni)*(V2_prev-V02_sredni)+sqrt(V02_sredni))+V2_prev;
h2_sredni = V2_sredni/A2;

% model dużego wejścia %
V1_duzy = V1_prev-alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_duzy,6)^5)*(V1_prev-V01_duzy)+nthroot(V01_duzy,6))...
    + T*F1_prev + T*Fd_prev;
V2_duzy = alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_duzy,6)^5)*(V1_prev-V01_duzy)+nthroot(V01_duzy,6))...
    - alpha2*T*sqrt(1/A2)*((1/2)*sqrt(1/V02_duzy)*(V2_prev-V02_duzy)+sqrt(V02_duzy))+V2_prev;
h2_duzy = V2_duzy/A2;

% model bardzo dużego wejścia %
V1_bardzo_duzy = V1_prev-alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_bardzo_duzy,6)^5)*(V1_prev-V01_bardzo_duzy)+nthroot(V01_bardzo_duzy,6))...
    + T*F1_prev + T*Fd_prev;
V2_bardzo_duzy = alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01_bardzo_duzy,6)^5)*(V1_prev-V01_bardzo_duzy)+nthroot(V01_bardzo_duzy,6))...
    - alpha2*T*sqrt(1/A2)*((1/2)*sqrt(1/V02_bardzo_duzy)*(V2_prev-V02_bardzo_duzy)+sqrt(V02_bardzo_duzy))+V2_prev;
h2_bardzo_duzy = V2_bardzo_duzy/A2;


% defuzyfikacja wyjścia i zmiennych stanu %
h2 = (h2_bardzo_maly*bardzo_male + h2_maly*male + h2_sredni*srednie + h2_duzy*duze + h2_bardzo_duzy*bardzo_duze)...
    /(bardzo_male+male+srednie+duze+bardzo_duze);
V2 = (V2_bardzo_maly*bardzo_male + V2_maly*male + V2_sredni*srednie + V2_duzy*duze + V2_bardzo_duzy*bardzo_duze)...
    /(bardzo_male+male+srednie+duze+bardzo_duze);
V1 = (V1_bardzo_maly*bardzo_male + V1_maly*male + V1_sredni*srednie + V1_duzy*duze + V1_bardzo_duzy*bardzo_duze)...
    /(bardzo_male+male+srednie+duze+bardzo_duze);


% uwzględnienie ograniczenia %
if h2 < 0
    h2 = 0;
end

end