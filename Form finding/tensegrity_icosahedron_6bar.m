clear;clc;
addpath(fileparts(cd))

obj=tensegrity(6,10,1,0,0,'icosahedron'); 
F=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
obj=connectivity_icosahedron(obj,0);
obj=tensegrity_setup(obj);
base=[1,5,11];
obj=solve_statics(obj,F,0,base);
obj=center_of_mass(obj);
statics_plot(obj);
statics_display(obj)
