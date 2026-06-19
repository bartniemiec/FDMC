function [h2, V1, V2] = model_liniowy(F1_in_kT_prev,Fd_prev,V1_prev,V2_prev,T,...
    F01,F0D,H02)

% stałe %
A2 = 410;
C1 = 0.85;
alpha1 = 22;
alpha2 = 26;

% punkt linearyzacji
F1_prev = F1_in_kT_prev;
V01 = C1*((F01+F0D)/alpha1)^6;
V02 = H02*A2;

% zlinearyzowane równania stanu %
V1 = V1_prev-alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01,6)^5)*(V1_prev-V01)+nthroot(V01,6))...
    + T*F1_prev + T*Fd_prev;
V2 = alpha1*T*nthroot(1/C1,6)*...
    ((1/6)*(nthroot(1/V01,6)^5)*(V1_prev-V01)+nthroot(V01,6))...
    - alpha2*T*sqrt(1/A2)*((1/2)*sqrt(1/V02)*(V2_prev-V02)+sqrt(V02))+V2_prev;
h2 = V2/A2;

% zastosowanie ograniczeń %
if h2 < 0
    h2 = 0;
end

end




