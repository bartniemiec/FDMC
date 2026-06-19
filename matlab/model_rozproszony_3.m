function [h2, V1, V2] = model_rozproszony_3(F1_in_kT_prev,Fd_prev,V1_prev,V2_prev,T)

% stałe %
A2 = 410;
C1 = 0.85;
alpha1 = 22;
alpha2 = 26;

F1_prev = F1_in_kT_prev;
H2_prev = V2_prev/A2;

% punkt pracy dla zbioru "małego" wyjścia %
F01_maly = 20;
F0D_maly = 12.5;
H02_maly = 1.5625;

% punkt pracy dla zbioru "średniego" wyjścia %
F01_sredni = 95;
F0D_sredni = 12.5;
H02_sredni = 17.0950;

% punkt pracy dla zbioru "dużego" wyjścia %
F01_duzy = 150;
F0D_duzy = 12.5;
H02_duzy = 39.062499999995640;


% obliczenie punktu linearyzacji dla zbiorów rozmytych %
V01_maly = C1*((F01_maly+F0D_maly)/alpha1)^6;
V02_maly = H02_maly*A2;

V01_sredni = C1*((F01_sredni+F0D_sredni)/alpha1)^6;
V02_sredni = H02_sredni*A2;

V01_duzy = C1*((F01_duzy+F0D_duzy)/alpha1)^6;
V02_duzy = H02_duzy*A2;


% obliczenie przynależności do zbiorów rozmytych %
if H2_prev <= 8
male = 1;
srednie = 0;
duze = 0;
elseif H2_prev <= 16
male =  (-1/8)*H2_prev + 2;
srednie = (1/8)*H2_prev - 1; 
duze = 0;
elseif H2_prev <= 24
male = 0;
srednie = 1;
duze = 0;
elseif H2_prev <= 32
male = 0;
srednie =  (-1/24)*H2_prev + 2;
duze = (1/24)*H2_prev - 1; 
else
male = 0;
srednie = 0;
duze = 1;
end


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

% defuzyfikacja wyjścia i zmiennych stanu %
h2 = (h2_maly*male  + h2_sredni*srednie + h2_duzy*duze)/(male+srednie+duze);
V2 = (V2_maly*male + V2_sredni*srednie + V2_duzy*duze)/(male+srednie+duze);
V1 = (V1_maly*male + V1_sredni*srednie + V1_duzy*duze)/(male+srednie+duze);

% uwzględnienie ograniczenia %
if h2 < 0
    h2 = 0;
end

end