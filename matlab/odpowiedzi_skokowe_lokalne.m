function s_r = odpowiedzi_skokowe_lokalne(plots)
h2 = [];
V1 = [];
V2 = [];
t = [];
T=2;
skoki = [20,50,90,120,150];
s_r = zeros(10000,5);


for i = 1:5
for k = 1:10000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = poprawiony_model_rozproszony_5(skoki(i),12.5,0.85*((85+12.5)/22)^6,410*14.0625 ,T);
    else
    [h2(k), V1(k), V2(k)]  = poprawiony_model_rozproszony_5(skoki(i),12.5,V1(k-1),V2(k-1),T);
    end
end
s_r(:,i) = (h2-14.0625)/(skoki(i)-85);

if(plots == true)
figure(i)
plot(t,s_r(:,i));
hold on
end

s_n = zeros(10000,5);

for k = 1:10000
    t(k) = k*T;
    if k == 1
    [h2(k), V1(k), V2(k)] = model_nieliniowy(skoki(i),12.5,0.85*((85+12.5)/22)^6,410*14.0625 ,T);
    else
    [h2(k), V1(k), V2(k)]  = model_nieliniowy(skoki(i),12.5,V1(k-1),V2(k-1),T);
    end
end
s_n(:,i) = (h2-14.0625)/(skoki(i)-85);

if(plots == true)
plot(t,s_n(:,i));
hold off
legend('model rozmyty','model nieliniowy')
title("skok jednostkowy z przeskalowanego skoku do "+skoki(i))
end
end
end
