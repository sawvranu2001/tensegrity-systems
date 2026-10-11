clear;clc;
addpath(fileparts(cd))

obj=tensegrity(3,10,1,0.5,0,'prism'); %B(no of bars),lb0,ls0 (%cm)
F=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
base=[1,2,3];
P=[4,5,6];
obj=connectivity_T3(obj,P);
obj=tensegrity_setup(obj);
obj=solve_statics(obj,F,0,base);
obj=center_of_mass(obj);
statics_plot(obj)
statics_display(obj)

% Define initial nodal coordinates
N0=[obj.x;obj.y;obj.z];

%constraint
c=[1:obj.B,(1:obj.B)+obj.B*2,(1:obj.B)+obj.B*2*2];
%c=[1,7,8,13,14,15];
A=zeros(size(c,2),obj.B*6); b=zeros(size(c,2),1);
for i=1:size(c,2)
    A(i,c(i))=1;
    b(i)=obj.q(c(i));
end

% Vector of Initial Nodal Positions and Velocities
Z0= [N0;0*N0;0]; %[Position; Velocity; Work]

tsim=0:1e-3:2.5;
obj=solve_dynamics(obj,tsim,Z0,A,b);


x=obj.q_dy(:,1:obj.B*2)';
y=obj.q_dy(:,obj.B*2+1:4*obj.B)';
z=obj.q_dy(:,4*obj.B+1:6*obj.B)';

Dx=obj.Dq_dy(:,1:obj.B*2)';
Dy=obj.Dq_dy(:,obj.B*2+1:4*obj.B)';
Dz=obj.Dq_dy(:,4*obj.B+1:6*obj.B)';

DDx=obj.DDq_dy(:,1:obj.B*2)';
DDy=obj.DDq_dy(:,obj.B*2+1:4*obj.B)';
DDz=obj.DDq_dy(:,4*obj.B+1:6*obj.B)';
Etot=obj.E_tot;
E_error=obj.E_error;


for i=1:obj.B*2
    figure('Name',strcat('p node',string(i)))
    hold on
    ax1=subplot(3,1,1);
    hold on
    plot(ax1,tsim,x(i,:),'Color','r');
    legend(strcat("mp=",string(obj.mp)),'Location','best')
    ylabel('x(t)')
    title(strcat('Position : node ',string(i)))
    grid on
    ax2=subplot(3,1,2);
    hold on
    plot(ax2,tsim,y(i,:),'Color','r');
    ylabel('y(t)')
    grid on
    ax3=subplot(3,1,3);
    hold on
    plot(ax3,tsim,z(i,:),'Color','r')
    ylabel('z(t)')
    grid on
    %saveas(gcf,strcat('p node',string(i),'.png'))
    hold off
end

for i=1:obj.B*2
    figure('Name',strcat('v node',string(i)))
    hold on
    ax1=subplot(3,1,1);
    hold on
    plot(ax1,tsim,Dx(i,:),'Color','r')
    legend(strcat("mp=",string(obj.mp)),'Location','best')
    ylabel('v_x(t)')
    title(strcat('Velocity : node',string(i)))
    grid on
    ax2=subplot(3,1,2);
    hold on
    plot(ax2,tsim,Dy(i,:),'Color','r')
    ylabel('v_y(t)')
    grid on
    ax3=subplot(3,1,3);
    hold on
    plot(ax3,tsim,Dz(i,:),'Color','r')
    ylabel('v_z(t)')
    grid on
    %saveas(gcf,strcat('v node',string(i),'.png'))
    hold off
end

for i=1:obj.B*2
    figure('Name',strcat('a node',string(i)))
    hold on
    ax1=subplot(3,1,1);
    hold on
    plot(ax1,tsim,DDx(i,:),'Color','r')
    legend(strcat("mp=",string(obj.mp)),'Location','best')
    ylabel('a_x(t)')
    title(strcat('Acceleration : node',string(i)))
    grid on
    ax2=subplot(3,1,2);
    hold on
    plot(ax2,tsim,DDy(i,:),'Color','r')
    ylabel('a_y(t)')
    grid on
    ax3=subplot(3,1,3);
    hold on
    plot(ax3,tsim,DDz(i,:),'Color','r')
    ylabel('a_z(t)')
    grid on
    %saveas(gcf,strcat('a node',string(i),'.png'))
    hold off
end

figure('Name',strcat('E',string(i)))
hold on
ax1=subplot(2,1,1);
hold on
plot(ax1,tsim,Etot,'Color','r')
legend(strcat("mp=",string(obj.mp)),'Location','best')
ylabel('J')
title('Total Energy of the system')
grid on

ax2=subplot(2,1,2);
hold on
plot(ax2,tsim,E_error,'Color','r')
ylabel('J')
title('Error in Energy of the system')
grid on
%saveas(gcf,strcat('Energy',string(i),'.png'))
hold off

for i=1:size(tsim,2)
cx=obj.C*x(:,i);
cy=obj.C*y(:,i);
cz=obj.C*z(:,i);
lb(:,i)=sqrt(cx(1:obj.B).^2+cy(1:obj.B).^2+cz(1:obj.B).^2);
ls(:,i)=sqrt(cx(obj.B+1:end).^2+cy(obj.B+1:end).^2+cz(obj.B+1:end).^2);
end

st1([4:6])=["4,5","5,6","6,4"];
st2([7:9])=["1,6","2,4","3,5"];
col=["k","g","r"]; l=["-.","--",":"];
figure('Name','Length poly')
hold on
for i=4:6
  plot(tsim,ls(i,:)*1e2,'Displayname',strcat('Ls_{',st1(i),'}'),'LineStyle',l(i-3),'Color',col(i-3),'LineWidth',2)  
end
legend('Location','best')
ylabel('Ls(t) (cm)'); xlabel('t (sec)');
grid on
hold off

figure('Name','Length side')
hold on
for i=7:9
  plot(tsim,ls(i,:)*1e2,'Displayname',strcat('Ls_{',st2(i),'}'),'LineStyle',l(i-6),'Color',col(i-6),'LineWidth',2)  
end
legend('Location','best')
ylabel('Ls(t) (cm)'); xlabel('t (sec)');
grid on
hold off


Ts=tsim(2)-tsim(1);
Fs=1/Ts;
for k=4:6 
    XX{k-3,1}=x(k,:);
    XX{k-3,2}=y(k,:);
    XX{k-3,3}=z(k,:);
end
col=['r','k','b'];
for k=4:6
    figure('Name',strcat('frequency',string(k)))
    for i=1:3
        nfft=length(XX{k-3,i});
        ff=fft(XX{k-3,i},nfft); %magnitude+i(phase)
        xfft=(1:nfft)/tsim(end);
        yfft=abs(ff);
        p2=plot(xfft,yfft,col(i));
        hold on
        xlim([2,20])
    end
    legend('x','y','z','Location','best')
    xlabel('Natural frequency (Hz)')
    ylabel('Normalized amplitude')
    title(strcat('frequency domain : node ',string(k)))
    grid on
    %saveas(gcf,strcat('Hz',string(k),'.png'))
    hold off
end

%% To run Stimulation 
%fps=60; %frames per second
%stimulation(obj,60);



