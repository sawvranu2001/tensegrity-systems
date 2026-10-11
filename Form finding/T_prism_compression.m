clear;clc; addpath(fileparts(cd))

B=[3,4,5];
for k=1:size(B,2)
obj=tensegrity(B(k),10,1,0,0,'prism'); %B(no of bars),lb0,ls0 (%cm)
F=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
obj=connectivity_T3(obj,0);
obj=tensegrity_setup(obj);
base=[1,2,3];
obj=solve_statics(obj,F,0,base);
obj=center_of_mass(obj);
a{k,1}=obj; b{k}=obj;
statics_plot(obj)
statics_display(obj)
end

for k=1:size(B,2)
h{k}(1)=a{k,1}.z(end); lb{k}(1)=a{k,1}.lb(1); ls12{k}(1)=a{k,1}.ls(1); ls16{k}(1)=a{k,1}.ls(end);
i=1;load{k}(1)=0; al{k}(1)=a{k,1}.alpha;
while i<100
    i=i+1;
    dL=exp(i*1e-2); load{k}(i)=load{k}(i-1)+dL;
    F=zeros(3,b{k}.B*2);
    F(3,:)=load{k}(i)/B(k)*[ones(1,b{k}.B),-ones(1,b{k}.B)];
    obj=b{k};
    obj=solve_statics(obj,F,a{k,i-1}.q,base);
    obj=center_of_mass(obj);
    if all(abs(obj.fun)>1e-5) && obj.z(end)>0
        load{k}(i)=[];
        break;
    else
        a{k,i}=obj;
        h{k}(i)=obj.z(end);  lb{k}(i)=obj.lb(1); ls12{k}(i)=obj.ls(1); ls16{k}(i)=obj.ls(end);
        al{k}(i)=obj.alpha;
    end
end
end

col=["r","b","k"]; lw=["-","--",":"];
figure('Name','loading1');
hold on
for k=1:size(B,2)
p1=plot(load{k},ls12{k}*1e2,'DisplayName','Ls_{1,2}','LineWidth',2,'LineStyle',lw(1),'Color',col(k));
p2=plot(load{k},ls16{k}*1e2,'DisplayName',strcat('Ls_{1,',string(2*B(k)),'}'),'LineWidth',2,'LineStyle',lw(2),'Color',col(k));
p3=plot(load{k},h{k}*1e2,'DisplayName',strcat('h_',string(B(k))),'LineWidth',2,'LineStyle',lw(3),'Color',col(k));
end
legend('Location','best','NumColumns',3)
ylabel('(cm)');
xlabel('Total load (N)'); 
title('Varying load')
grid on
hold off

col=["r","b","k"]; lw=["-","--",":"];
figure('Name','loading2');
hold on
for k=1:size(B,2)
p1=plot(load{k},al{k},'DisplayName',strcat('alpha_',string(B(k))),'LineWidth',2,'LineStyle',lw(1),'Color',col(k));
end
legend('Location','best')
ylabel('(deg)');
xlabel('Total load (N)'); 
title('Varying load')
grid on
hold off









