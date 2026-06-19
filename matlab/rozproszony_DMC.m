function u_now = rozproszony_DMC(Mp,K,y_now,u_prev,y_zad, Upp,...
                         D, N, Nu)

H2_prev = y_now;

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

u_r = [0,0,0,0,0];

% pierwszy lokalny regulator rozmyty %
if bardzo_male ~= 0
u_r(1) = DMC(Mp{1},K{1}, y_now,u_prev,y_zad, Upp,D, N, Nu);
end

% drugi lokalny regulator rozmyty %
if male ~= 0
u_r(2) = DMC(Mp{2},K{2}, y_now,u_prev,y_zad, Upp,D, N, Nu);
end

% trzeci lokalny regulator rozmyty %
if srednie ~= 0
u_r(3) = DMC(Mp{3},K{3}, y_now,u_prev,y_zad, Upp,D, N, Nu);
end

% czwarty lokalny regulator rozmyty %
if duze ~= 0
u_r(4) = DMC(Mp{4},K{4}, y_now,u_prev,y_zad, Upp,D, N, Nu);
end

% piąty lokalny regulator rozmyty %
if bardzo_duze ~= 0
u_r(5) = DMC(Mp{5},K{5}, y_now,u_prev,y_zad, Upp,D, N, Nu);
end

u_now = (u_r(1)*bardzo_male+u_r(2)*male+u_r(3)*srednie+u_r(4)*duze+u_r(5)*bardzo_duze)/...
    (bardzo_male+male+srednie+duze+bardzo_duze);

% limit sterowania
if u_now < 0
   u_now = 0;

end