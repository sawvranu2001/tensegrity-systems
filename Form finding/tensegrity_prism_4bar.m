clear;clc;
addpath(fileparts(cd))

obj=tensegrity(4,10,1,0,0,'prism');  %B(no of bars),lb0,ls0 (%cm)
F=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
obj=connectivity_T3(obj,0);
obj=tensegrity_setup(obj);
base=[1,2,3];
obj=solve_statics(obj,F,0,base);
obj=center_of_mass(obj);
statics_plot(obj);
statics_display(obj)
