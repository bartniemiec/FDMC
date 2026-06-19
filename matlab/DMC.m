function u_now = DMC(Mp,K,y_now,u_prev,y_zad, Upp,...
                         D, N, Nu)

% zapis wektorowy wartości aktualnego wyjścia %
Y_NOW = [];
for i = 1:N
Y_NOW(i) = y_now;
end

% sprawdzenie czasu dyskretnego %
k = length(u_prev)+1;

% utworzenie wektora przeszłych przyrostów sterowania %
DELTA_U_P = [];
for i = 1:D-1
    if k - i - 1 > 0
        DELTA_U_P(i) = u_prev(k-i)-u_prev(k-i-1);
    elseif k - i > 0
        DELTA_U_P(i) = u_prev(k-i)-Upp;
    else
        DELTA_U_P(i) = 0;
    end
end

% obliczenie wektora odpowiedzi swobodnej %
Y0 = Y_NOW + Mp*DELTA_U_P';

% zapis wektorowy wartości zadanej %
Y_ZAD = [];
for i = 1:N
    Y_ZAD(i) = y_zad;
end

% obliczanie wektora przyrostów sterowania
DELTA_U = K*(Y_ZAD-Y0);

% calculating new control value
if k == 1
u_now = Upp+DELTA_U(1);
else
u_now = u_prev(k-1)+DELTA_U(1);
end

% ograniczenie sterowania %
if u_now < 0
   u_now = 0;

end