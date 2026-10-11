clear;clc;
obj=tensegrity(3,10,1,0,0,'prism'); %B(no of bars),lb0,ls0 (%cm)
F=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
obj=connectivity_T3(obj,0);
obj=tensegrity_setup(obj);
base=[1,2,3];
obj=solve_statics(obj,F,0,base);
obj=center_of_mass(obj);
statics_plot(obj);
statics_display(obj)

k=(2:10)';
%single
D=ones(size(k))*1e-4;
f=ones(size(k));
m1=2*ones(size(k));
m2=3*ones(size(k));

h=zeros(size(k,1)+1,1); h(1)=obj.zn{1}(end);
lb=zeros(size(k,1)+1,1); lb(1)=obj.lbn{1}(1);
ls12=zeros(size(k,1)+1,1); ls12(1)=obj.lsn{1}(1);
ls16=zeros(size(k,1)+1,1); ls16(1)=obj.lsn{1}(end);
al=zeros(size(k,1)+1,1); al(1)=obj.alpha_n{1}(end);
for i=1:size(k,1)
    obj=solve_eq_T3(obj,f(i),m1(i),m2(i),D(i),k(i));
    fprintf('lb0 = \n');disp(obj.lb0n{k(i)});
    fprintf('\n x,y,z = \n');disp([obj.xn{k(i)},obj.yn{k(i)},obj.zn{k(i)}]); h(k(i))=obj.zn{k(i)}(end);
    fprintf('\n lb = \n');disp(obj.lbn{k(i)}); lb(k(i))=obj.lbn{k(i)}(1);
    fprintf('\n ls = \n');disp(obj.lsn{k(i)}); ls12(k(i))=obj.lsn{k(i)}(1); ls16(k(i))=obj.lsn{k(i)}(end);
    fprintf(strcat('angle O1 and O'+string(obj.B*2)));disp(obj.alpha_n{k(i)}); al(k(i))=obj.alpha_n{k(i)};
end

%animate(obj);

figure('Name','dim');
yyaxis left
plot(ls12*1e2,ls16*1e2,'DisplayName','Ls16','LineWidth',2);
hold on
plot(ls12*1e2,h*1e2,'DisplayName','h','LineWidth',2);
plot(ls12*1e2,lb*1e2,'DisplayName','Lb','LineWidth',2);
ylabel('(cm)');
yyaxis right
plot(ls12*1e2,al,'DisplayName','alpha','LineWidth',2);
xlabel('Ls12 (cm)'); ylabel('(deg)'); 
legend 
grid on
hold off







