function u_now = SL_DMC(Mp,K,y_now,u_prev,y_zad, Upp,...
                         D, N, Nu)

u_now = DMC(Mp,K, y_now,u_prev,y_zad, Upp,D, N, Nu);

% limit sterowania
if u_now < 0
   u_now = 0;

end