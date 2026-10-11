clear;clc;
obj=tensegrity_prism_fmin(3,10,1); %B(no of bars),lb0,ls0 (%cm)
obj=connectivity(obj);
obj=solve_eq(obj);

fprintf('lb0 = ');disp(obj.lb0);
fprintf('ls0 = ');disp(obj.ls0);
fprintf('aluminimum bar EAb = ');disp(obj.EAb);
fprintf('rubber EAs = ');disp(obj.EAs);
fprintf('\n x,y,z = \n');disp([obj.x,obj.y,obj.z]);
fprintf('\n lb = \n');disp(obj.lb);
fprintf('\n ls = \n');disp(obj.ls);
fprintf(strcat('angle O1 and O'+string(obj.B*2)));disp(obj.alpha);

k=2;
D=ones(size(k))*1e-4;
%single
f=ones(size(k));
m1=2*ones(size(k));
m2=3*ones(size(k));

h=zeros(size(k,1)+1,1); h(1)=obj.zn{1}(end);
lb=zeros(size(k,1)+1,1); lb(1)=obj.lbn{1}(1);
ls12=zeros(size(k,1)+1,1); ls12(1)=obj.lsn{1}(1);
ls16=zeros(size(k,1)+1,1); ls16(1)=obj.lsn{1}(end);
for i=1:size(k,1)
    obj=solve_eq_T3(obj,f(i),m1(i),m2(i),D(i),k(i));
    fprintf('lb0 = \n');disp(obj.lb0n{k(i)});
    fprintf('\n x,y,z = \n');disp([obj.xn{k(i)},obj.yn{k(i)},obj.zn{k(i)}]); h(k(i))=obj.zn{k(i)}(end);
    fprintf('\n lb = \n');disp(obj.lbn{k(i)}); lb(k(i))=obj.lbn{k(i)}(1);
    fprintf('\n ls = \n');disp(obj.lsn{k(i)}); ls12(k(i))=obj.lsn{k(i)}(1); ls16(k(i))=obj.lsn{k(i)}(end);
    fprintf(strcat('angle O1 and O'+string(obj.B*2)));disp(obj.alpha_n{k(i)});
end

animate(obj);


