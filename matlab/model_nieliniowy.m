function [h2, V1, V2] = model_nieliniowy(F1,Fd,V1_prev,V2_prev,T)

% stałe %
A2 = 410;
C1 = 0.85;
alpha1 = 22;
alpha2 = 26;

% równania stanu %
V1 = V1_prev-alpha1*T*nthroot(V1_prev/C1,6) + T*F1 + T*Fd;
V2 = alpha1*T*nthroot(V1_prev/C1,6) - alpha2*T*sqrt(V2_prev/A2)+V2_prev;
h2 = V2/A2;

% ograniczenia modelu %
if V1 < 0
    V1 = 0;
end
if V2 < 0
    V2 = 0;
end
if h2 < 0
    h2 = 0;
end

end




