function test_poprawy_modelu_rozproszonego_5(skok)

T=0.1;

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:150000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625 ,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(skok,12.5,V1(k-1),V2(k-1),T);
    end
end

plot(t,h2);
hold on

h2 = [];
V1 = [];
V2 = [];
t = [];

for k = 1:150000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = poprawiony_model_rozproszony_5(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625 ,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = poprawiony_model_rozproszony_5(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = poprawiony_model_rozproszony_5(skok,12.5,V1(k-1),V2(k-1),T);
    end
end
plot(t,h2);

for k = 1:150000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_rozproszony_5(85,12.5,0.85*((85+12.5)/22)^6,410*14.0625 ,T);
    elseif k < 400*(1/T)
    [h2(k), V1(k), V2(k)]  = model_rozproszony_5(85,12.5,V1(k-1),V2(k-1),T);
    else
    [h2(k), V1(k), V2(k)]  = model_rozproszony_5(skok,12.5,V1(k-1),V2(k-1),T);
    end
end
plot(t,h2);
hold off
legend('model nieliniowy', 'poprawiony model rozproszony', 'model rozproszony')
end