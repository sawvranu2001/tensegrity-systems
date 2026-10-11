classdef tensegrity
    %TENSEGRITY_PRISM
    properties
        type;
        rb; mb; mp; %radius and mass of bar and point mass
        Ib; %moment of inertia of bars
        EAb; EAs; %EAb=E*A for bar; EAs=E*A for string
        cd; %damping coefficient
        B; S; P; %B=No of bars; S=No of strings %P=No of point mass
        C; L; %C=connectivity matrix %L=location of point mass
        Xb; Xg; Xs; %vector of members - bars, COM, strings mem=X*q
        Xp; %point mass
        f %external force vector f=[Fx';Fy';Fx']
        base; 
        xc; yc; zc; COM;
        %%statics
        x; y; z; %F=0(no net force acting on the structure); %[x,y,z]=coordinates of the nodes
        lb0; %lb0=rest length of bars
        ls0; %ls0=rest length of strings
        lb; %lb=length of bars
        ls; %ls=length of strings
        q0; q %q0=[x;y;z] (starting point); q=[x;y;z] at equilibrium
        fun; %function value
        
        %%Dynamics
        fext; %external force
        q_dy; %position 
        Dq_dy; %velocity
        DDq_dy; %acceleration
        E_tot; %total energy of system
        E_error; %error in energy
        time;
        
        %%Equilibrium at each step
        %Similar to the previous variables but for every iteration
        fun_n={}; xn={}; yn={}; zn={}
        lb0n={}; ls0n={}; lbn={}; lsn={}
        var0; var; qn={}
        
        alpha; alpha_n %angle between O1 and O6
        poly %shape formed by nodes Ex: triangle for 3bars
    end
    
    methods
        function obj=tensegrity(B,lb0,ls0,mp,c,type) %lb0,ls0 (%cm)
            obj.B=B; obj.type=type; obj.mp=mp;
            obj.lb0=lb0*1e-2;
            obj.ls0=ls0*1e-2; %m
            obj.rb=0.015; %m
            obj.EAb=69e9*(pi*obj.rb^2); %aluminium
            obj.EAs=2e6*5e-6; %rubber
            rho_al=2700; %kg/m^3
            obj.mb=rho_al*(pi*obj.rb^2)*obj.lb0;
            obj.cd=c;
        end
        
        function obj=connectivity_T3(obj,P)
            obj.S=3*obj.B;
            Cb=[-eye(obj.B),eye(obj.B)];
            Cs=zeros(obj.S,obj.B*2);
            o1=[1:obj.B,1];
            for i=1:obj.B
                Cs(i,o1(i))=-1;
                Cs(i,o1(i+1))=1;
            end
            Cs(obj.B+1:2*obj.B,obj.B+1:end)=Cs(1:obj.B,1:obj.B);
            
            o2=1:obj.B;o2=[o2(end),o2(1:end-1)];
            m=zeros(obj.B);
            for i=1:size(m,1)
                m(i,o2(i))=1;
            end
            Cs(2*obj.B+1:end,:)=[-eye(obj.B),m];
            obj.C=[Cb;Cs];
            
            obj.P=size(P,2);
            if P~=0
                obj.L=zeros(size(P,2),obj.B*2);
                for i=1:size(P,2)
                    for j=1:obj.B*2
                        if P(i)==j
                            obj.L(i,j)=1;
                        end
                    end
                end
            else
                obj.L=zeros(size(P,2),obj.B*2);
            end
            
        end
        
        function obj=connectivity_icosahedron(obj,P)
            obj.S=24;
                %1     2     3     4     5     6     7     8     9    10    11    12
            Cb=[
                -1     1     0     0     0     0     0     0     0     0     0     0   %1-2                 
                 0     0    -1     1     0     0     0     0     0     0     0     0   %3-4
                 0     0     0     0    -1     1     0     0     0     0     0     0   %5-6
                 0     0     0     0     0     0    -1     1     0     0     0     0   %7-8
                 0     0     0     0     0     0     0     0    -1     1     0     0   %9-10
                 0     0     0     0     0     0     0     0     0     0    -1     1   %11-12
                 ];

                %1     2     3     4     5     6     7     8     9    10    11    12
            Cs=[
                -1     0     0     0     0     0     0     0     1     0     0     0   %1-9
                -1     0     0     0     0     0     0     0     0     0     1     0   %1-11
                 0    -1     0     0     0     0     0     0     1     0     0     0   %2-9
                 0    -1     0     0     0     0     0     0     0     0     1     0   %2-11
                 0     0    -1     0     0     0     0     0     0     1     0     0   %3-10
                 0     0    -1     0     0     0     0     0     0     0     0     1   %3-12
                 0     0     0    -1     0     0     0     0     0     1     0     0   %4-10
                 0     0     0    -1     0     0     0     0     0     0     0     1   %4-12
                 1     0     0     0    -1     0     0     0     0     0     0     0   %5-1
                 0     0     1     0    -1     0     0     0     0     0     0     0   %5-3
                 1     0     0     0     0    -1     0     0     0     0     0     0   %6-1
                 0     0     1     0     0    -1     0     0     0     0     0     0   %6-3
                 0     0     0     1     0     0    -1     0     0     0     0     0   %7-4
                 0     1     0     0     0     0    -1     0     0     0     0     0   %7-2
                 0     0     0     1     0     0     0    -1     0     0     0     0   %8-4
                 0     1     0     0     0     0     0    -1     0     0     0     0   %8-2
                 0     0     0     0     0     1     0     0    -1     0     0     0   %9-6
                 0     0     0     0     0     0     0     1    -1     0     0     0   %9-8
                 0     0     0     0     0     1     0     0     0    -1     0     0   %10-6
                 0     0     0     0     0     0     0     1     0    -1     0     0   %10-8
                 0     0     0     0     1     0     0     0     0     0    -1     0   %11-5
                 0     0     0     0     0     0     1     0     0     0    -1     0   %11-7
                 0     0     0     0     1     0     0     0     0     0     0    -1   %12-5
                 0     0     0     0     0     0     1     0     0     0     0    -1   %12-7
                 ];
            obj.C=[Cb;Cs];
            obj.P=size(P,2);
            if P~=0
                obj.L=zeros(size(P,2),obj.B*2);
                for i=1:size(P,2)
                    for j=1:obj.B*2
                        if P(i)==j
                            obj.L(i,j)=1;
                        end
                    end
                end
            else
                obj.L=zeros(size(P,2),obj.B*2);
            end
        end
        
        function obj=tensegrity_setup(obj)
            %vectors with the kth member equal to one and the rest zero.
            b_n=eye(obj.B); %bar 
            s_n=eye(obj.S); %string 
            p_n=eye(size(obj.L,1)); %point mass
            Cb=obj.C(1:obj.B,:); Cs=obj.C(obj.B+1:end,:);
            %vector connecting nodes of kth member (m-bar,COM bar, string)
            %representation Ex: m_k=Xm_k*q
            obj.Xb=num2cell(zeros(1,size(b_n,1))); %bar
            obj.Xg=num2cell(zeros(1,size(b_n,1))); %COM
            obj.Xs=num2cell(zeros(1,size(s_n,1))); %string
            obj.Xp=num2cell(zeros(1,size(p_n,1))); %point mass
            for i=1:size(obj.Xb,2)
                obj.Xb{i}=kron(eye(3),b_n(:,i)'*Cb);
                obj.Xg{i}=1/2*kron(eye(3),b_n(:,i)'*abs(Cb));
            end
            
            for i=1:size(obj.Xs,2)
               obj.Xs{i}=kron(eye(3),s_n(:,i)'*Cs); 
            end
            
            for i=1:size(obj.Xp,2)
               obj.Xp{i}=kron(eye(3),p_n(:,i)'*obj.L); 
            end
            
        end
        
        function obj=solve_statics(obj,Fext,q0,base)
            k=0; obj.base=base;
            options = optimset('Display','on');
            options.Algorithm='levenberg-marquardt';
            options.MaxIter=1e30;
            options.MaxFunEvals=1e30;
            options.TolFun=1e-10;
            options.TolX=1e-15;
            Fext=[Fext(1,:),Fext(2,:),Fext(3,:)]';
            while true
                k=k+1; 
                if isequal(obj.type,'prism')
                    if any(q0)
                        obj.q0=q0;
                    elseif obj.B==3
                        obj.q0=[0.00929889268706780;0.0463489247762243;0.000933251202776941;0.0915025911735790;0.0642741739133104;0.000141905820240296;0.00303852724949177;0.0208470223305320;0.0454966145002097;0.0127266033325133;0.000864768787809034;0.0727079601148527;0.0354116466056586;0.0780445946096025;0.0436656641635291;0.0436554782372268;0.00492131803564864;0.00496319015193902];
                    elseif obj.B==4
                        obj.q0=[0.0106652770180584;0.0961898080855054;0.000463422413406744;0.0774910464711502;0.0817303220653433;0.0868694705363510;0.00844358455109103;0.0399782649098897;0.0259870402850654;0.0800068480224308;0.0431413827463545;0.0910647594429523;0.0181847028302853;0.0263802916521990;0.0145538980384717;0.0136068558708664;0.0869292207640089;0.0579704587365570;0.0549860201836332;0.0144954798223727;0.0853031117721894;0.0622055131485066;0.0350952380892271;0.0513249539867053];
                    elseif obj.B==5
                        obj.q0=[0.0384619124369411;0.0582986382747674;0.0251806122472313;0.0290440664276979;0.0617090884393223;0.0265280909810029;0.0824376266688835;0.0982663399721950;0.0730248792267598;0.0343877004114983;0.0584069333278452;0.0107769015243743;0.0906308150649733;0.0879653724481905;0.0817760559370642;0.0260727999055465;0.0594356250664331;0.00225125927402318;0.0425259320214135;0.0312718886820616;0.0161484744311750;0.0178766186752368;0.0422885689100085;0.00942293388877347;0.0598523668756741;0.0470924256358334;0.0695949313301608;0.0699887849928292;0.0638530758271838;0.00336038360664295];
                    else
                        obj.q0=rand((obj.B*2)*3,1)*1e-1;
                    end
                elseif isequal(obj.type,'icosahedron')
                    d=rand;
                    obj.q0=[
                        1;-1;1;-1;d;d;-d;-d;0;0;0;0; 
                        0;0;0;0;1;-1;1;-1;-d;-d;d;d; 
                        -d;-d;d;d;0;0;0;0;-1;1;-1;1];
                else
                    obj.q0=rand((obj.B*2)*3,1)*1e-1;
                end
                obj.q =  fsolve(@(qq) statics(qq,obj,Fext),obj.q0,options);
                [obj.fun,obj.lb,obj.ls,obj.x,obj.y,obj.z]=statics(obj.q,obj,Fext);
                if all(obj.ls>=obj.ls0) && all(obj.lb<=obj.lb0)
                    break;
                end
            end
            [n,~]=plane(obj);
            obj=rotation_axes(obj,n);
            obj=transform_plane(obj);
            obj.q=[obj.x;obj.y;obj.z];

            [obj.fun,obj.lb,obj.ls,obj.x,obj.y,obj.z]=statics(obj.q,obj,Fext);
            a=[obj.x(1);obj.y(1)];
            b=[obj.x(end);obj.y(end)];
            a=a/norm(a);b=b/norm(b);
            obj.alpha=round(rad2deg(acos(dot(a,b))),2);

            obj.fun_n{1}=obj.fun;
            obj.xn{1}=obj.x; obj.yn{1}=obj.y; obj.zn{1}=obj.z;
            obj.lb0n{1}=obj.lb0; obj.ls0n{1}=obj.ls0;
            obj.lbn{1}=obj.lb; obj.lsn{1}=obj.ls;
            obj.qn{1}=obj.q;
            obj.alpha_n{1}=obj.alpha;

        end
        
        function [fun,lb,ls,x,y,z]=statics(qq,obj,fext)
            x=qq(1:(obj.B*2));
            y=qq((2*obj.B)+1:2*(2*obj.B));
            z=qq(2*(2*obj.B)+1:end);
            cx=obj.C*x;
            cy=obj.C*y;
            cz=obj.C*z;
            A=[obj.C'*diag(cx);obj.C'*diag(cy);obj.C'*diag(cz)];
            lb=sqrt(cx(1:obj.B).^2+cy(1:obj.B).^2+cz(1:obj.B).^2);
            ls=sqrt(cx(obj.B+1:end).^2+cy(obj.B+1:end).^2+cz(obj.B+1:end).^2);
            Qb=(((lb-obj.lb0)/obj.lb0)*obj.EAb)./lb;
            Qs=(((ls-obj.ls0)/obj.ls0)*obj.EAs)./ls;
            Q=[Qb;Qs];
            fun=fext-A*Q;
        end
        
        function obj=center_of_mass(obj)
            obj.COM=zeros(3,1);
            obj.xc=zeros(obj.B,1); obj.yc=zeros(obj.B,1); obj.zc=zeros(obj.B,1);
            for i=1:obj.B
                bg=obj.Xg{i}*obj.q;
                obj.xc(i)=bg(1); obj.yc(i)=bg(2); obj.zc(i)=bg(3); 
            end
            obj.COM(1)=sum(obj.xc*obj.mb)/(obj.mb*obj.B);
            obj.COM(2)=sum(obj.yc*obj.mb)/(obj.mb*obj.B);
            obj.COM(3)=sum(obj.zc*obj.mb)/(obj.mb*obj.B);
        end
        
        function statics_plot(obj)
            [n,c]=plane(obj); %n(1)x+n(2)y+n(3)z=c
            labels=string(1:obj.B*2);
            figure('Name','tensegrity')
            scatter3(obj.x,obj.y,obj.z,'filled');
            hold on
            text(obj.x+1e-3,obj.y+1e-3,obj.z+1e-3,labels);
            T_plot(obj,obj.x,obj.y,obj.z);
            [X,Y] = meshgrid(min(obj.x):1e-4:max(obj.x),min(obj.y):1e-4:max(obj.y));
            Z=(c-(n(1)*X+n(2)*Y))/n(3);
            s=surf(X,Y,Z);
            s.EdgeColor = 'none'; s.FaceColor='y';
            scatter3(obj.COM(1),obj.COM(2),obj.COM(3),'filled');
            xlabel('X');ylabel('Y');zlabel('Z');
            title(strcat('Tensegrity '+string(obj.B)+' bars'));
            grid on
            hold off
        end
        
        function statics_display(obj)
            fprintf(strcat(string(obj.B),' bar Tensegrity ',obj.type));
            fprintf('\nlb0 = ');disp(obj.lb0);
            fprintf('ls0 = ');disp(obj.ls0);
            fprintf('aluminimum bar EAb = ');disp(obj.EAb);
            fprintf('rubber EAs = ');disp(obj.EAs);
            fprintf('\n x,y,z = \n');disp([obj.x,obj.y,obj.z]);
            fprintf('\n lb = \n');disp(obj.lb);
            fprintf('\n ls = \n');disp(obj.ls);
            fprintf(strcat('angle O1 and O'+string(obj.B*2)));disp(obj.alpha);
        end
        
        function obj=solve_dynamics(obj,tsim,Z0,A,b)
            options = odeset('RelTol',1e-10,'AbsTol',1e-10); % ODE options
            [Zdot,E0,~,~,~,~]=dynamics(0,Z0,obj,A,b);
            
            Z=zeros(size(tsim,1),obj.B*2*3*2+1);  %@t [pos,vel,Wf]
            DZ=zeros(size(tsim,1),obj.B*2*3*2+1); %@t [vel,acc,DWf]
            E_t=zeros(size(tsim,1),1);            %@t E=T(t)+Vg(t)+Vs(t)
            dE=zeros(size(tsim,1),1);             %@t dE=E-(E(0)+Wf)
            obj.fext=zeros(size(tsim,1),obj.B*2*3);  %@t fext
            Z(1,:)=Z0'; DZ(1,:)=Zdot'; 
            E_t(1)=E0;  dE(1)=0; 
            for i=1:size(tsim,2)-1
                [~,sol] = ode45(@(t,Z) dynamics(t,Z,obj,A,b),[tsim(i),tsim(i+1)],Z(i,:),options);
                Vu=sol(end,:)';
                [~,E,E_q,E_dq,R,Rq,obj.fext(i,:)]=dynamics(tsim(i+1),Vu,obj,A,b);
                Vc=correction(tsim(i+1),obj,Vu,E0,E,E_q,E_dq,R,Rq,A,b);
                %Vc=Vu;
                Z(i+1,:)=Vc'; Wf=Vc(end);
                [Zdot,E,~,~,~,~,~]=dynamics(tsim(i+1),Vc,obj,A,b);
                DZ(i+1,:)=Zdot'; 
                E_t(i+1)=E;
                dE(i+1)=E_t(i+1)-E0-Wf;
            end
            
            obj.time=tsim';
            obj.q_dy=Z(:,1:obj.B*6);
            obj.Dq_dy=Z(:,obj.B*6+1:end-1);
            obj.DDq_dy=DZ(:,obj.B*6+1:end-1);
            obj.E_tot=E_t;
            obj.E_error=dE;
        end
        
         function fext=external_force(obj,t) %should be updated for different cases 
            fval=0;
            fext=zeros(3,obj.B*2); %F=[Fx;Fy;Fz]
            fext(3,:)=fval*[zeros(1,obj.B),-ones(1,obj.B)];
            fext=[fext(1,:)';fext(2,:)';fext(3,:)'];
         end
        
        function [Zdot,E,E_q,E_dq,R,Rq,fext]=dynamics(t,Z,obj,A,b)
            obj.Ib=obj.mb/12*(3*obj.rb^2+obj.lb.^2);
            
            pos=Z(1:obj.B*6);
            vel=Z(obj.B*6+1:end-1); 
            fext=external_force(obj,t);
            
            %KE/T = 1/2*vel'*Mb*vel
            Mb=zeros(obj.B*6,obj.B*6); Mp=zeros(obj.B*6,obj.B*6);
            for i=1:obj.B
                Mb=Mb+(obj.mb*(obj.Xg{i}'*obj.Xg{i})+(obj.Ib(i)/obj.lb(i)^2)*(obj.Xb{i}'*obj.Xb{i}));
            end
            for i=1:obj.P
                Mp=Mp+obj.mp*(obj.Xp{i}'*obj.Xp{i});
            end
            M=Mb+Mp;
            T=1/2*vel'*M*vel;
            DT_vel=vel'*M;
            
            %Gravity PE/Vg = -G'*pos
            g=[0;0;-9.806]; %gravity vector
            G=zeros(1,obj.B*6);
            for i=1:obj.B
                G=G+g'*obj.mb*obj.Xg{i};
            end
            for i=1:obj.P
                G=G+g'*obj.mp*obj.Xp{i};
            end
            G=G';
            Vg=-G'*pos;
            DVg_pos=-G';
            
            %Spring PE/Vs = 1/2*pos'*Y*kron(Q.^2./K,eye(obj.B*6))*pos
            Y=zeros(obj.B*6,obj.B*6*obj.S);
            for i=1:obj.S
                Y(:,(obj.B*6*(i-1)+1):obj.B*6*i)=obj.Xs{i}'*obj.Xs{i};
            end
            K=zeros(obj.S,1); %stiffness
            for i=1:obj.S
                K(i)=obj.EAs/obj.ls0;
            end
            Q=zeros(obj.S,1); %force
            str_l=zeros(obj.S,1);
            for i=1:obj.S
                str_l(i)=sqrt(pos'*obj.Xs{i}'*obj.Xs{i}*pos);
                if str_l(i)>=obj.ls0
                    Q(i)=K(i)*(1-obj.ls0/str_l(i));
                else
                    Q(i)=0;
                end
            end
            Vs=1/2*pos'*Y*kron(Q.^2./K,eye(obj.B*6))*pos;
            DVs_pos=pos'*Y*kron(Q,eye(3*obj.B*2));
            
            %damper
            fd=zeros(size(fext)); fdk=cell(size(obj.Xs));
            for i=1:obj.S
                sk=obj.Xs{i}*pos; dsk=obj.Xs{i}*vel;
                if str_l(i)>=obj.ls0
                    fdk{i}=-obj.cd*(dsk'*sk)*sk/(sk'*sk);
                else
                    fdk{i}=zeros(3,1);
                end
                fd=fd+obj.Xs{i}'*fdk{i};
            end
            fext=fext+fd;
            %Equation of motion
            %D/Dt(d/d\d{q}(T))=\dd{q}'*M
            %d/dq(Vg)=-G'
            %d/dq(Vs)=q'*Xs*kron(eye(3)*Q)
            
            zeta1=-kron(Q',eye(3*obj.B*2))*Y'*pos+G+fext;
            
            R=zeros(obj.B+size(A,1),1);
            for i=1:obj.B
                R(i,:)=(pos'*obj.Xb{i}'*obj.Xb{i}*pos)-obj.lb(i)^2;
            end
            R(obj.B+1:end,:)=A*pos-b;
            
            Rq=zeros(obj.B+size(A,1),obj.B*6);
            for i=1:obj.B
                Rq(i,:)=2*pos'*obj.Xb{i}'*obj.Xb{i};
            end
            Rq(obj.B+1:end,:)=A;
            
            zeta2=zeros(obj.B+size(A,1),1);
            for i=1:obj.B
                zeta2(i)=2*vel'*obj.Xb{i}'*obj.Xb{i}*vel;
            end
            zeta2(obj.B+1:end)=zeros(size(A,1),1);
            
            acc=M\(zeta1-Rq'/((Rq/M)*Rq')*(zeta2+(Rq/M)*zeta1));
            lambda=-((Rq/M)*Rq')\(zeta2+(Rq/M)*zeta1);
            DWf=fext'*vel;
            
            Zdot=[vel;acc;DWf];
            E=T+Vg+Vs;
            E_q=DVg_pos+DVs_pos; E_dq=DT_vel;
        end
        
        function Vc=correction(t,obj,Vu,E0,E,E_q,E_dq,R,Rq,A,b)
            while true
                qu=Vu(1:obj.B*6); Dqu=Vu(obj.B*6+1:end-1); Wfu=Vu(end);
                if norm(R)>1e-13 || abs(E-E0-Wfu)>1e-13
                    I3n=eye(obj.B*6);
                    X=zeros(size(R,1),obj.B*6);
                    for i=1:obj.B*6
                        for j=1:obj.B
                            mat=obj.Xb{j}'*obj.Xb{j};
                            X(j,:)= 2*mat(:,i);
                        end
                        X(obj.B+1:end,:)=zeros(size(R,1)-obj.B,obj.B*6);
                        X = X+X*Dqu*I3n(i,:);
                    end
                    
                    Ac=[Rq,zeros(size(Rq)),zeros(size(Rq,1),1);X,Rq,zeros(size(Rq,1),1);E_q,E_dq,-1];
                    bc=[-R;-Rq*Dqu;E0-E+Wfu];
                    Vu = Ac'/(Ac*Ac')*bc + Vu;
                    [~,E,E_q,E_dq,R,Rq]=dynamics(t,Vu,obj,A,b);
                else
                    Vc=Vu;
                    break
                end
            end
        end
        
        function obj=solve_eq_T3(obj,f,m1,m2,D,k)
            obj.fun_n{k}=zeros(size(obj.fun));
            obj.xn{k}=zeros(size(obj.x)); obj.yn{k}=zeros(size(obj.y)); obj.zn{k}=zeros(size(obj.z));
            obj.lb0n{k}=zeros(size(obj.lb0)); obj.ls0n{k}=obj.ls0;
            obj.lbn{k}=zeros(size(obj.lb)); obj.lsn{k}=zeros(size(obj.ls));
            obj.qn{k}=zeros(size(obj.q));
            
            obj.xn{k}(f)=obj.xn{k-1}(f);
            obj.yn{k}(f)=obj.yn{k-1}(f);
            obj.zn{k}(f)=obj.zn{k-1}(f);
            
            vf=[obj.xn{k-1}(f);obj.yn{k-1}(f);0]; 
            vm1=[obj.xn{k-1}(m1);obj.yn{k-1}(m1);0];
            d=D*((vf-vm1)/norm(vf-vm1)); %towards fixed %+D towards f; -D away f
            
            obj.xn{k}(m1)=(obj.xn{k-1}(m1)+d(1));
            obj.yn{k}(m1)=(obj.yn{k-1}(m1)+d(2));
            obj.zn{k}(m1)=0; obj.zn{k}(m2)=0;
            
            
            options = optimset('Display','on');
            options.Algorithm='levenberg-marquardt';
            options.MaxIter=1e30;
            options.MaxFunEvals=1e30;
            options.TolFun=1e-10;
            options.TolX=1e-10;
            
            obj.var0=zeros(12,1);
            
            while true
                obj.var0(1)=obj.lb0; 
                obj.var0(2)=obj.xn{k-1}(m2); obj.var0(3:5)=obj.xn{k-1}(4:6);
                obj.var0(6)=obj.yn{k-1}(m2); obj.var0(7:9)=obj.yn{k-1}(4:6);
                obj.var0(10:12)=obj.zn{k-1}(4:6);
                obj.var =  fsolve(@(var) statics_T3(var,obj,m2,k),obj.var0,options);
                [obj.fun_n{k},obj.lb0n{k},obj.lbn{k},obj.lsn{k},obj.xn{k},obj.yn{k},obj.zn{k}]=statics_T3(obj.var,obj,m2,k);
                
                if all(obj.lsn{k}>=obj.ls0) && all(obj.lbn{k}<=obj.lb0n{k}) && abs(obj.zn{k}(end))>=1e-6 
                    break;
                end
            end
            
            obj.poly= polyshape(obj.xn{k}(1:obj.B),obj.yn{k}(1:obj.B));
            [Gx,Gy]=centroid(obj.poly);
            vG=[Gx;Gy];
            a=[obj.xn{k}(1);obj.yn{k}(1)]-vG;
            b=[obj.xn{k}(end);obj.yn{k}(end)]-vG;
            a=a/norm(a);b=b/norm(b);
            obj.alpha_n{k}=round(rad2deg(acos(dot(a,b))),2);
        end
        
        function [F,lb0,lb,ls,x,y,z]=statics_T3(var,obj,m2,k)
            x=obj.xn{k};y=obj.yn{k};z=obj.zn{k};
            lb0=var(1);
            x(m2)=var(2); x(4:6)=var(3:5);
            y(m2)=var(6); y(4:6)=var(7:9);
            z(4:6)=var(10:12);
            
            cx=obj.C*x;
            cy=obj.C*y;
            cz=obj.C*z;
            A=[obj.C'*diag(cx);obj.C'*diag(cy);obj.C'*diag(cz)];
            lb=sqrt(cx(1:obj.B).^2+cy(1:obj.B).^2+cz(1:obj.B).^2);
            ls=sqrt(cx(obj.B+1:end).^2+cy(obj.B+1:end).^2+cz(obj.B+1:end).^2);
            Qb=(((lb-lb0)./lb0)*obj.EAb)./lb;
            Qs=(((ls-obj.ls0)./obj.ls0)*obj.EAs)./ls;
            Q=[Qb;Qs];
            F=A*Q;
        end
        
        
        function obj=solve_eq2_T3(obj,f,m1,m2,fval,k)
            obj.fun_n{k}=zeros(size(obj.fun));
            obj.xn{k}=zeros(size(obj.x)); obj.yn{k}=zeros(size(obj.y)); obj.zn{k}=zeros(size(obj.z));
            obj.lb0n{k}=zeros(size(obj.lb0)); obj.ls0n{k}=obj.ls0;
            obj.lbn{k}=zeros(size(obj.lb)); obj.lsn{k}=zeros(size(obj.ls));
            obj.qn{k}=zeros(size(obj.q));
            
            Fext=zeros(3,obj.B*2); 
            vf=[obj.xn{k-1}(f);obj.yn{k-1}(f);0]; 
            vm1=[obj.xn{k-1}(m1);obj.yn{k-1}(m1);0];
            Fext(:,m1)=fval*((vf-vm1)/norm(vf-vm1)); %towards fixed %+D towards f; -D away f
            Fext(:,f)=-fval*((vf-vm1)/norm(vf-vm1)); 
            slope=(vf(2)-vm1(2))/(vf(1)-vm1(1));
            Fext=[Fext(1,:),Fext(2,:),Fext(3,:)]';
            
            obj.xn{k}(f)=obj.xn{k-1}(f);
            obj.yn{k}(f)=obj.yn{k-1}(f);
            obj.zn{k}(f)=obj.zn{k-1}(f);
            obj.zn{k}(m1)=0; obj.zn{k}(m2)=0;
            
            
            options = optimset('Display','on');
            options.Algorithm='levenberg-marquardt';
            options.MaxIter=1e30;
            options.MaxFunEvals=1e30;
            options.TolFun=1e-10;
            options.TolX=1e-10;
            
            obj.var0=zeros(13,1);
            
            while true
                obj.var0(1)=obj.xn{k-1}(m1); obj.var0(2)=obj.xn{k-1}(m2); 
                obj.var0(3:5)=obj.xn{k-1}(4:6); 
                obj.var0(6)=obj.yn{k-1}(m1); obj.var0(7)=obj.yn{k-1}(m2);
                obj.var0(8:10)=obj.yn{k-1}(4:6);
                obj.var0(11:13)=obj.zn{k-1}(4:6);
                obj.var =  fsolve(@(var) statics2_T3(var,obj,k,f,m1,m2,slope,Fext),obj.var0,options);
                [obj.fun_n{k},obj.lbn{k},obj.lsn{k},obj.xn{k},obj.yn{k},obj.zn{k}]=statics2_T3(obj.var,obj,k,f,m1,m2,slope,Fext);
                obj.qn{k}=[obj.xn{k};obj.yn{k};obj.zn{k}];
                if all(obj.lsn{k}>=obj.ls0) && all(obj.lbn{k}<=obj.lb0) 
                    break;
                end
            end
            
            obj.poly= polyshape(obj.xn{k}(1:obj.B),obj.yn{k}(1:obj.B));
            [Gx,Gy]=centroid(obj.poly);
            vG=[Gx;Gy];
            a=[obj.xn{k}(1);obj.yn{k}(1)]-vG;
            b=[obj.xn{k}(end);obj.yn{k}(end)]-vG;
            a=a/norm(a);b=b/norm(b);
            obj.alpha_n{k}=round(rad2deg(acos(dot(a,b))),2);
        end
        
        function [F,lb,ls,x,y,z]=statics2_T3(var,obj,k,f,m1,m2,slope,fext)
            x=obj.xn{k};y=obj.yn{k};z=obj.zn{k};
            x(m1)=var(1); x(m2)=var(2);
            x(4:6)=var(3:5);
            y(m1)=var(6); y(m2)=var(7);
            y(4:6)=var(8:10);
            z(4:6)=var(11:13);
            
            cx=obj.C*x;
            cy=obj.C*y;
            cz=obj.C*z;
            A=[obj.C'*diag(cx);obj.C'*diag(cy);obj.C'*diag(cz)];
            lb=sqrt(cx(1:obj.B).^2+cy(1:obj.B).^2+cz(1:obj.B).^2);
            ls=sqrt(cx(obj.B+1:end).^2+cy(obj.B+1:end).^2+cz(obj.B+1:end).^2);
            Qb=(((lb-obj.lb0)./obj.lb0)*obj.EAb)./lb;
            Qs=(((ls-obj.ls0)./obj.ls0)*obj.EAs)./ls;
            Q=[Qb;Qs];
            F=fext-A*Q;
            F(19)=y(m1)-y(f)-slope*(x(m1)-x(f));
        end
        
        function obj = rotation(obj,w,phi,th)
            w=deg2rad(w);
            phi=deg2rad(phi);
            th=deg2rad(th);
            %ROTATION MATRIX
            %rotation about z-axis --th
            R_z=[
                 cos(th), sin(th),0;
                -sin(th), cos(th),0;
                    0   ,   0    ,1
                ];
            %rotation about x-axis --w
            R_x=[
                1,   0   ,   0   ;
                0, cos(w), sin(w);
                0,-sin(w), cos(w)
                ];
            %rotation about y-axis --phi
            R_y=[
                cos(phi), 0 , -sin(phi);
                   0    , 1 ,     0    ;
                sin(phi), 0 ,  cos(phi);
                ];

            R=R_x*R_y*R_z;
            new=zeros(size(obj.x,1),3);
            for i=1:size(obj.x,1)
                new(i,:)=R*[obj.x(i);obj.y(i);obj.z(i)];
            end
            obj.x=new(:,1);
            obj.y=new(:,2);
            obj.z=new(:,3);
        end
        
        function [n,c]=plane(obj)
            p=cell(1,3);
            for i=1:3
                p{i}=[obj.x(obj.base(i));obj.y(obj.base(i));obj.z(obj.base(i))];
            end
            v{1}=p{2}-p{1};
            v{2}=p{3}-p{2};
            n=cross(v{1},v{2});
            n=n/norm(n);
            c=dot(p{1},n);
        end
        
        function obj=rotation_axes(obj,n)
            %n(1)x+n(2)y+n(3)z=0
            xv=[1;0;0];
            yv=[0;1;0];
            %z=0
            x1=1;y1=-n(1)/n(2);
            v1=[x1;y1;0]/norm([x1;y1;0]);
            if y1>=0
                r1=rad2deg(acos(dot(v1,xv)));
            elseif y1<0
                r1=-rad2deg(acos(dot(v1,xv)));
            end
            obj = rotation(obj,0,0,r1);
            [n,~]=plane(obj);
            y2=1;z2=-n(2)/n(3);
            v2=[0;y2;z2]/norm([0;y2;z2]);
            if z2>=0
                r2=rad2deg(acos(dot(v2,yv)));
            elseif z2<0
                r2=-rad2deg(acos(dot(v2,yv)));
            end
            obj = rotation(obj,r2,0,0);
        end
        
        function obj=transform_plane(obj)
            xv=[1;0;0];

            obj.z=obj.z-obj.z(1); 
            if obj.z(end)<0
                obj.z=-obj.z;
            end
            
            obj.y=obj.y-obj.y(1);
            if isequal(obj.type,'prism')
                obj.poly= polyshape(obj.x(1:obj.B),obj.y(1:obj.B));
            elseif isequal(obj.type,'icosahedron')
                obj.poly=polyshape(obj.x(obj.base),obj.y(obj.base));
            end
            [Gx,Gy]=centroid(obj.poly);
            vG=[Gx;Gy;0];
            v1G=[obj.x(1);obj.y(1);obj.z(1)]-vG;
            v1G=v1G/norm(v1G);
            if Gy<=0
                r1=rad2deg(acos(dot(v1G,xv)));
            elseif Gy>0
                r1=-rad2deg(acos(dot(v1G,xv)));
            end
            obj = rotation(obj,0,0,r1);
            obj.y=obj.y-obj.y(1);
            
            if isequal(obj.type,'prism')
                obj.poly= polyshape(obj.x(1:obj.B),obj.y(1:obj.B));
            elseif isequal(obj.type,'icosahedron')
                obj.poly=polyshape(obj.x(obj.base),obj.y(obj.base));
            end
            [Gx,Gy]=centroid(obj.poly);
            vG=[Gx;Gy;0];
            obj.x=obj.x-vG(1);obj.y=obj.y-vG(2);obj.z=obj.z-vG(3);
            
        end
        
        function T_plot(obj,x,y,z)
            C1=(abs(obj.C)+obj.C)/2; C2=(abs(obj.C)-obj.C)/2;
            X=[C1*x,C2*x];Y=[C1*y,C2*y];Z=[C1*z,C2*z];
            for i=1:obj.B
                plot3(X(i,:),Y(i,:),Z(i,:),'Color','k','LineWidth',3);
            end
            for i=obj.B+1:size(X,1)
                plot3(X(i,:),Y(i,:),Z(i,:),'Color','r','LineWidth',0.1);
            end
        end
        
        function animate(obj,fr)
            t=(0:size(obj.qn,2)-1)*1e-1;
            xt=zeros(size(t,2),6);
            yt=zeros(size(t,2),6);
            zt=zeros(size(t,2),6);
            for k=1:size(t,2)
                for j=1:obj.B*2
                xt(k,j)=obj.xn{k}(j);
                yt(k,j)=obj.yn{k}(j); 
                zt(k,j)=obj.zn{k}(j); 
                end
            end
            f1=figure('Name','an1');
            for k=1:size(t,2)
                clf
                labels=string(1:obj.B*2);
                scatter3(obj.xn{k},obj.yn{k},obj.zn{k},'filled');
                hold on
                text(obj.xn{k}+1e-3,obj.yn{k}+1e-3,obj.zn{k}+1e-3,labels);
                T_plot(obj,obj.xn{k},obj.yn{k},obj.zn{k});
                
                %trajectory
                for trj=1:obj.B*2
                    plot3(xt(:,trj),yt(:,trj),zt(:,trj)); 
                end
                
                view(80,35)
                
                grid on
                xlim([min(min(xt))-2e-3,max(max(xt))+2e-3]); 
                ylim([min(min(yt))-2e-3,max(max(yt))+2e-3]); 
                zlim([min(min(zt)),max(max(zt))+2e-3])
                xlabel('X');ylabel('Y');zlabel('Z');
                title({strcat('Tensegrity prism '+string(obj.B)+' bars'),strcat('t = ',string(t(k)))});
                
                movieV1(k)=getframe(f1);
                pause(0.2)
            end
            hold off
            
            f2=figure('Name','an2');
            for k=1:size(t,2)
                clf
                labels=string(1:obj.B*2);
                scatter3(obj.xn{k},obj.yn{k},obj.zn{k},'filled');
                hold on
                text(obj.xn{k}+1e-3,obj.yn{k}+1e-3,obj.zn{k}+1e-3,labels);
                T_plot(obj,obj.xn{k},obj.yn{k},obj.zn{k});
                
                %trajectory
                for trj=1:obj.B*2
                    plot3(xt(:,trj),yt(:,trj),zt(:,trj)); 
                end
                view(2)
                
                grid on
                xlim([min(min(xt))-2e-3,max(max(xt))+2e-3]); 
                ylim([min(min(yt))-2e-3,max(max(yt))+2e-3]); 
                zlim([min(min(zt)),max(max(zt))+2e-3]);
                xlabel('X');ylabel('Y');zlabel('Z');
                title({strcat('Tensegrity prism '+string(obj.B)+' bars'),strcat('t = ',string(t(k)))});
                
                movieV2(k)=getframe(f2);
                pause(0.2)
            end
            hold off
            
            vid=VideoWriter('tensegrity_prism3_1.mp4');
            vid.Quality = 25;
            vid.FrameRate=fr;
            open(vid);
            writeVideo(vid,movieV1);
            close(vid);
            
            vid=VideoWriter('tensegrity_prism3_2.mp4');
            vid.Quality = 25;
            vid.FrameRate=fr;
            open(vid);
            writeVideo(vid,movieV2);
            close(vid);
        end
        
        function stimulation(obj,fr)
            t=obj.time;
            xdy=obj.q_dy(:,1:obj.B*2)';
            ydy=obj.q_dy(:,obj.B*2+1:4*obj.B)';
            zdy=obj.q_dy(:,4*obj.B+1:6*obj.B)';
            f1=figure('Name','Stimulation1');
            for k=1:size(t,1)
                clf
                labels=string(1:obj.B*2);
                
                scatter3(xdy(:,k),ydy(:,k),zdy(:,k),'filled');
                hold on
                text(xdy(:,k)+1e-3,ydy(:,k)+1e-3,zdy(:,k)+1e-3,labels);
                T_plot(obj,xdy(:,k),ydy(:,k),zdy(:,k));
                
                %trajectory
                for trj=1:obj.B*2
                    plot3(xdy(trj,:),ydy(trj,:),zdy(trj,:)); 
                end
                view(80,35)
                
                grid on
                xlim([min(min(xdy))-1e-3,max(max(xdy))+1e-3]); 
                ylim([min(min(ydy))-1e-3,max(max(ydy))+1e-3]); 
                zlim([min(min(zdy)),max(max(zdy))+1e-3]);
                xlabel('X');ylabel('Y');zlabel('Z');
                title({strcat('Tensegrity prism '+string(obj.B)+' bars'),strcat('t = ',string(t(k)))});
                
                movieV1(k)=getframe(f1);
                pause(0.01)
            end
            hold off
            
            f2=figure('Name','Stimulation2');
            for k=1:size(t,1)
                clf
                labels=string(1:obj.B*2);
                
                scatter3(xdy(:,k),ydy(:,k),zdy(:,k),'filled');
                hold on
                text(xdy(:,k)+1e-3,ydy(:,k)+1e-3,zdy(:,k)+1e-3,labels);
                T_plot(obj,xdy(:,k),ydy(:,k),zdy(:,k));
                
                %trajectory
                for trj=1:obj.B*2
                    plot3(xdy(trj,:),ydy(trj,:),zdy(trj,:)); 
                end
                view(2)
                
                grid on
                xlim([min(min(xdy))-1e-3,max(max(xdy))+1e-3]); 
                ylim([min(min(ydy))-1e-3,max(max(ydy))+1e-3]); 
                zlim([min(min(zdy)),max(max(zdy))+1e-3]);
                xlabel('X');ylabel('Y');zlabel('Z');
                title({strcat('Tensegrity prism '+string(obj.B)+' bars'),strcat('t = ',string(t(k)))});
                
                movieV2(k)=getframe(f2);
                pause(0.01)
            end
            hold off
            
            vid=VideoWriter('tensegrity_prism stimulation 1');
            vid.FrameRate=fr;
            open(vid);
            writeVideo(vid,movieV1);
            close(vid)
            
            vid=VideoWriter('tensegrity_prism stimulation 2');s
            vid.FrameRate=fr;
            open(vid);
            writeVideo(vid,movieV2);
            close(vid)
            
            
        end
        
    end
end

