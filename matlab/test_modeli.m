function test_modeli(skok, zaklocenie)
h2 = [];
V1 = [];
V2 = [];
t = [];
T=0.1;

figure(1)
hold on
for k = 1:100000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625 ,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(skok,zaklocenie,V1(k-1),V2(k-1),T);
    end
end

xlabel('t');
ylabel('h_2');
plot(t,h2);

hold on

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:100000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_liniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T,85,12.5,14.0625);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_liniowy(85,12.5,V1(k-1),V2(k-1),T,85,12.5,14.0625);
    else
    [h2(k), V1(k), V2(k)]  = model_liniowy(skok,zaklocenie,V1(k-1),V2(k-1),T,85,12.5,14.0625);
    end
end
plot(t,h2);

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:100000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_rozproszony_2(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_rozproszony_2(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_rozproszony_2(skok,zaklocenie,V1(k-1),V2(k-1),T);
    end
end
plot(t,h2)

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:100000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_rozproszony_3(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_rozproszony_3(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_rozproszony_3(skok,zaklocenie,V1(k-1),V2(k-1),T);
    end
end
plot(t,h2)

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:100000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_rozproszony_4(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_rozproszony_4(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_rozproszony_4(skok,zaklocenie,V1(k-1),V2(k-1),T);
    end
end
plot(t,h2)

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:100000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_rozproszony_5(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_rozproszony_5(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_rozproszony_5(skok,zaklocenie,V1(k-1),V2(k-1),T);
    end
end
plot(t,h2)
hold off
legend('nieliniowy','liniowy','rozproszony 2', 'rozproszony 3','rozproszony 4', 'rozproszony 5'); 

end