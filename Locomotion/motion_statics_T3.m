clear;clc; addpath(fileparts(cd))

obj=tensegrity(3,10,1,0,0,'prism');
F=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
obj=connectivity_T3(obj,0);
obj=tensegrity_setup(obj);
base=[1,2,3];
obj=solve_statics(obj,F,0,base);
obj=center_of_mass(obj);
statics_plot(obj);
statics_display(obj);

%single
% ff=(0:1:5)';
% fval=[ff];
% k=(2:size(fval,1)+1)';
% f=[ones(size(ff))];
% m1=[2*ones(size(ff))];
% m2=[3*ones(size(ff))];


%cross
ff=(0:1:5)';
fval=[ff;flip(ff);ff;flip(ff)];
k=(2:size(fval,1)+1)';
f=[ones(size(ff));2*ones(size(ff));ones(size(ff));2*ones(size(ff))];
m1=[2*ones(size(ff));ones(size(ff));2*ones(size(ff));ones(size(ff))];
m2=[3*ones(size(ff));3*ones(size(ff));3*ones(size(ff));3*ones(size(ff))];


h=zeros(size(k,1)+1,1); h(1)=obj.zn{1}(end);
lb=zeros(size(k,1)+1,1); lb(1)=obj.lbn{1}(1);
ls12=zeros(size(k,1)+1,1); ls12(1)=obj.lsn{1}(1);
ls16=zeros(size(k,1)+1,1); ls16(1)=obj.lsn{1}(end);
al=zeros(size(k,1)+1,1); al(1)=obj.alpha_n{1}(end);
for i=1:size(k,1)
    obj=solve_eq2_T3(obj,f(i),m1(i),m2(i),fval(i),k(i));
    fprintf('lb0 = \n');disp(obj.lb0n{k(i)});
    fprintf('\n x,y,z = \n');disp([obj.xn{k(i)},obj.yn{k(i)},obj.zn{k(i)}]); h(k(i))=obj.zn{k(i)}(end);
    fprintf('\n lb = \n');disp(obj.lbn{k(i)}); lb(k(i))=obj.lbn{k(i)}(1);
    fprintf('\n ls = \n');disp(obj.lsn{k(i)}); ls12(k(i))=obj.lsn{k(i)}(1); ls16(k(i))=obj.lsn{k(i)}(end);
    fprintf(strcat('angle O1 and O'+string(obj.B*2)));disp(obj.alpha_n{k(i)}); al(k(i))=obj.alpha_n{k(i)};
end

animate(obj,2);








