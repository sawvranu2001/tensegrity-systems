classdef tensegrity_prism_fmin
    %TENSEGRITY_PRISM
    properties
        EAb; EAs %EAb=E*A for bar; EAs=E*A for string
        B; S %B=No of bars; S=No of strings
        C %C=connectivity matrix
        F; x; y; z %F=0(no net force acting on the structure); %[x,y,z]=coordinates of the nodes
        lb0; %lb0=rest length of bars
        ls0; %ls0=rest length of strings
        lb; %lb=length of bars
        ls; %ls=length of strings
        q0; q %q0=[x;y;z] 18var(starting point); q=[x;y;z] 18var at equilibrium
        
        %Similar to the previous variables but for every iteration
        Fn={}; xn={}; yn={}; zn={}
        lb0n={}; ls0n={}; lbn={}; lsn={}
        var0; var; qn={}
        
        alpha; alpha_n %angle between O1 and O6
        poly %shape formed by nodes Ex: triangle for 3bars
    end
    
    methods
        function obj=tensegrity_prism_fmin(B,lb0,ls0)
            obj.B=B; obj.S=3*B;
            obj.lb0=lb0*1e-2;
            obj.ls0=ls0*1e-2; %m
            obj.EAb=69e9*(pi*0.015^2); %aluminium
            obj.EAs=2e6*(5e-6);
        end
        function obj=connectivity(obj)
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
        end
        
        function obj=solve_eq(obj)
            k=0;
            options = optimset('Display','on');
            options.Algorithm='levenberg-marquardt';
            options.MaxIter=1e30;
            options.MaxFunEvals=1e30;
            options.TolFun=1e-10;
            options.TolX=1e-10;
            
            while true
                k=k+1;
                %initial value for 3bar tensegrity
                obj.q0=[0.00929889268706780;0.0463489247762243;0.000933251202776941;0.0915025911735790;0.0642741739133104;0.000141905820240296;0.00303852724949177;0.0208470223305320;0.0454966145002097;0.0127266033325133;0.000864768787809034;0.0727079601148527;0.0354116466056586;0.0780445946096025;0.0436656641635291;0.0436554782372268;0.00492131803564864;0.00496319015193902];
                %obj.q0=rand((obj.B*2)*3,1)*1e-1;
                
                obj.q =  fsolve(@(qq) statics(qq,obj),obj.q0,options);%solve
                
                [obj.F,obj.lb,obj.ls,obj.x,obj.y,obj.z]=statics(obj.q,obj);
                [n,c]=plane(obj); %n(1)x+n(2)y+n(3)z=c
                zz=(c-(n(1)*obj.x(end)+n(2)*obj.y(end)))/n(3);
                if all(obj.ls>=obj.ls0) && all(obj.lb<=obj.lb0) && abs(zz-obj.z(end))>=1e-6 
                    break;
                end
            end
            
            
            obj=rotation_axes(obj,n);
            obj=transform_plane(obj);
            
            obj.q=[obj.x;obj.y;obj.z];
            [n,c]=plane(obj); %n(1)x+n(2)y+n(3)z=c
            
            
            [obj.F,obj.lb,obj.ls,obj.x,obj.y,obj.z]=statics(obj.q,obj);
            a=[obj.x(1);obj.y(1)];
            b=[obj.x(end);obj.y(end)];
            a=a/norm(a);b=b/norm(b);
            obj.alpha=round(rad2deg(acos(dot(a,b))),2);
            
            %initializing the first equilibrium to cell{1}
            obj.Fn{1}=obj.F;
            obj.xn{1}=obj.x; obj.yn{1}=obj.y; obj.zn{1}=obj.z;
            obj.lb0n{1}=obj.lb0; obj.ls0n{1}=obj.ls0;
            obj.lbn{1}=obj.lb; obj.lsn{1}=obj.ls;
            obj.qn{1}=obj.q;
            
            %plot
            labels=string(1:obj.B*2);
            figure(1)
            scatter3(obj.x,obj.y,obj.z,'filled');
            hold on
            text(obj.x+1e-3,obj.y+1e-3,obj.z+1e-3,labels);
            T_plot(obj,obj.x,obj.y,obj.z);
            [X,Y] = meshgrid(min(obj.x):1e-4:max(obj.x),min(obj.y):1e-4:max(obj.y));
            Z=(c-(n(1)*X+n(2)*Y))/n(3);
            s=surf(X,Y,Z);
            s.EdgeColor = 'none';
            xlabel('X');ylabel('Y');zlabel('Z');
            title(strcat('Tensegrity prism '+string(obj.B)+' bars'));
            grid on
            hold off
        end
        
        function [F,lb,ls,x,y,z]=statics(qq,obj)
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
            F=A*Q;
            %%f=A*Q;%
            %%F=sum(f.^2);%
            %%disp(f);
            %%disp(F);%
        end
        
        function obj=solve_eq_T3(obj,f,m1,m2,D,k)
            %creating zero arrays for the next cell
            obj.Fn{k}=zeros(size(obj.F));
            obj.xn{k}=zeros(size(obj.x)); obj.yn{k}=zeros(size(obj.y)); obj.zn{k}=zeros(size(obj.z));
            obj.lb0n{k}=zeros(size(obj.lb0)); obj.ls0n{k}=obj.ls0;
            obj.lbn{k}=zeros(size(obj.lb)); obj.lsn{k}=zeros(size(obj.ls));
            obj.qn{k}=zeros(size(obj.q));
            
            %Displacement vector of node m2=2 along 1-2 
            vf=[obj.xn{k-1}(f);obj.yn{k-1}(f);0]; 
            vm1=[obj.xn{k-1}(m1);obj.yn{k-1}(m1);0];
            d=D*((vf-vm1)/norm(vf-vm1)); %towards fixed %+D towards f; -D away f
            
            %initializing for the fixed node and moving nodes
            obj.xn{k}(f)=obj.xn{k-1}(f);
            obj.yn{k}(f)=obj.yn{k-1}(f);
            obj.zn{k}(f)=obj.zn{k-1}(f);
            %obj.xn{k}(m1)=(obj.xn{k-1}(m1)+d(1));
            %obj.yn{k}(m1)=(obj.yn{k-1}(m1)+d(2));
            %obj.zn{k}(m1)=0; obj.zn{k}(m2)=0;
            
            options = optimset('Display','iter');
            %options.PlotFcns=@optimplotfval
            %options.Algorithm='quasi-newton';
            options.MaxIter=1e30;
            options.MaxFunEvals=1e30;
            options.ConstraintTolerance=1e-10;
            options.TolFun=1e-15;
            options.TolX=1e-15;
            
            %var=[n_x2  n_x3  n_x4  n_x5  n_x6  n_y2  n_y3  n_y4  n_y5  n_y6  n_z2  n_z3  n_z4  n_z5  n_z6  Qb1 Qb2 Qb3];
            obj.var0=zeros(18,1);
             while true
                 %starting point - var0 = from previous equilibrium state (line87)
                 %f=1, m1=2, m2=3
                 obj.var0(1)=obj.xn{k-1}(m1); obj.var0(2)=obj.xn{k-1}(m2); obj.var0(3:5)=obj.xn{k-1}(4:6);
                 obj.var0(6)=obj.yn{k-1}(m1); obj.var0(7)=obj.yn{k-1}(m2); obj.var0(8:10)=obj.yn{k-1}(4:6);
                 obj.var0(11)=obj.zn{k-1}(m1);obj.var0(12)=obj.zn{k-1}(m2);obj.var0(13:15)=obj.zn{k-1}(4:6);
                 obj.var0(16:18)=(((obj.lbn{k-1}-obj.lb0n{k-1})./obj.lb0n{k-1})*obj.EAb)./obj.lbn{k-1};
                 %obj.var0(16)=obj.lb0n{k-1};
                 %obj.var0(1:3)=(((obj.lbn{k-1}-obj.lb0n{k-1})./obj.lb0n{k-1})*obj.EAb)./obj.lbn{k-1}; 
                 %obj.var0(4)=obj.xn{k-1}(m2); obj.var0(5:7)=obj.xn{k-1}(4:6);
                 %obj.var0(8)=obj.yn{k-1}(m2); obj.var0(9:11)=obj.yn{k-1}(4:6);
                 %obj.var0(12:14)=obj.zn{k-1}(4:6);
                 %obj.var0=[-0.00512462337211759;-0.00512462355743575;-0.00929875809717099;0.000577349882137038;0.0104534581604238;-0.00987610806342272;0.00987610837116301;-0.00570197350039042;0.0114039476337370;-0.00570197366297962;0;0;0.0687895779868388;0.0687895780004291;0.0687895779974902;-855.161462968976;-855.161463228443;-855.161463617642];
                 %obj.var0=obj.var0+rand(18,1)*1e-4;
                 %minimization
                 obj.var =  lsqnonlin(@(var) statics_T3(var,obj,m1,m2,k,d),obj.var0,[],[],options);
                 %fprintf('fval');disp(fval);
                 %fprintf('grad');disp(grad);
                 [obj.Fn{k},obj.lb0n{k},obj.lbn{k},obj.lsn{k},obj.xn{k},obj.yn{k},obj.zn{k}]=statics_T3(obj.var,obj,m1,m2,k,d);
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
        
        function [F,lb0,lb,ls,x,y,z]=statics_T3(var,obj,m1,m2,k,d)
            x=obj.xn{k};y=obj.yn{k};z=obj.zn{k};
            %lb0=obj.lb0n{k-1};
            %x(m2)=var(4); x(4:6)=var(5:7);
            %y(m2)=var(8); y(4:6)=var(9:11);
            %z(4:6)=var(12:14);
            
            x(m1)=var(1);x(m2)=var(2); x(4:6)=var(3:5);
            y(m1)=var(6);y(m2)=var(7); y(4:6)=var(8:10);
            z(m1)=var(11);z(m2)=var(12); z(4:6)=var(13:15);
            lb0=obj.lb0n{k-1};
            %lb0=var(16);
            
            %equilibrium equations
            cx=obj.C*x;
            cy=obj.C*y;
            cz=obj.C*z;
            A=[obj.C'*diag(cx);obj.C'*diag(cy);obj.C'*diag(cz)];
            lb=sqrt(cx(1:obj.B).^2+cy(1:obj.B).^2+cz(1:obj.B).^2);
            
            ls=sqrt(cx(obj.B+1:end).^2+cy(obj.B+1:end).^2+cz(obj.B+1:end).^2);
            %Qb=(((lb-lb0)./lb0)*obj.EAb)./lb;
            Qb=var(16:18);
            Qs=(((ls-obj.ls0)./obj.ls0)*obj.EAs)./ls;
            Q=[Qb;Qs];
            
            F0=A*Q;
            %constraints
            %node f=1, node m1=2, node m2=3 are in the same plane z=0
            F0(19)=z(m1); 
            F0(20)=z(m2);
            %position of node m1=2 is displaced by a displacement vector d along 1-2
            F0(21)=x(m1)-(obj.xn{k-1}(m1)+d(1));
            F0(22)=y(m1)-(obj.yn{k-1}(m1)+d(2));
            
            %(Objective func)sum of squares of the above equations
            %F=sum(F0.^2);
            F=F0;
            
            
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
                p{i}=[obj.x(i);obj.y(i);obj.z(i)];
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
            
            obj.poly= polyshape(obj.x(1:obj.B),obj.y(1:obj.B));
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
            
            obj.poly= polyshape(obj.x(1:obj.B),obj.y(1:obj.B));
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
        function animate(obj)
            t=(0:size(obj.qn,2)-1)*1e-1;
            xt=zeros(size(t,2),3);
            yt=zeros(size(t,2),3);
            zt=zeros(size(t,2),3);
            for k=1:size(t,2)
                xt(k,1)=obj.xn{k}(1); xt(k,2)=obj.xn{k}(2); xt(k,3)=obj.xn{k}(3);
                yt(k,1)=obj.yn{k}(1); yt(k,2)=obj.yn{k}(2); yt(k,3)=obj.yn{k}(3);
                zt(k,1)=obj.zn{k}(1); zt(k,2)=obj.zn{k}(2); zt(k,3)=obj.zn{k}(3);
            end
            figure(2)
            for k=1:size(t,2)
                clf
                labels=string(1:obj.B*2);
                scatter3(obj.xn{k},obj.yn{k},obj.zn{k},'filled');
                hold on
                text(obj.xn{k}+1e-3,obj.yn{k}+1e-3,obj.zn{k}+1e-3,labels);
                T_plot(obj,obj.xn{k},obj.yn{k},obj.zn{k});
                
                %trajectory
                plot3(xt(:,1),yt(:,1),zt(:,1)); 
                plot3(xt(:,2),yt(:,2),zt(:,2));
                plot3(xt(:,3),yt(:,3),zt(:,3));
                view(80,35)
                
                grid on
                xlim([min(obj.xn{1})-2e-3,max(obj.xn{end})+2e-3]); 
                ylim([min(obj.yn{1})-2e-3,max(obj.yn{1})+2e-3]); 
                zlim([min(obj.zn{1})-2e-3,max(obj.zn{1})+2e-3]);
                xlabel('X');ylabel('Y');zlabel('Z');
                title({strcat('Tensegrity prism '+string(obj.B)+' bars'),strcat('t = ',string(t(k)))});
                
                movieV1(k)=getframe;
                pause(0.2)
            end
            hold off
            
            figure(3)
            for k=1:size(t,2)
                clf
                labels=string(1:obj.B*2);
                scatter3(obj.xn{k},obj.yn{k},obj.zn{k},'filled');
                hold on
                text(obj.xn{k}+1e-3,obj.yn{k}+1e-3,obj.zn{k}+1e-3,labels);
                T_plot(obj,obj.xn{k},obj.yn{k},obj.zn{k});
                
                %trajectory
                plot3(xt(:,1),yt(:,1),zt(:,1)); 
                plot3(xt(:,2),yt(:,2),zt(:,2));
                plot3(xt(:,3),yt(:,3),zt(:,3));
                view(2)
                
                grid on
                xlim([min(obj.xn{1})-2e-3,max(obj.xn{end})+2e-3]); 
                ylim([min(obj.yn{1})-2e-3,max(obj.yn{1})+2e-3]); 
                zlim([min(obj.zn{1})-2e-3,max(obj.zn{1})+2e-3]);
                xlabel('X');ylabel('Y');zlabel('Z');
                title({strcat('Tensegrity prism '+string(obj.B)+' bars'),strcat('t = ',string(t(k)))});
                
                movieV2(k)=getframe;
                pause(0.2)
            end
            hold off
            
            vid=VideoWriter('tensegrity_prism3_1');
            vid.FrameRate=2;
            open(vid);
            writeVideo(vid,movieV1);
            close(vid);
            
            vid=VideoWriter('tensegrity_prism3_2');
            vid.FrameRate=2;
            open(vid);
            writeVideo(vid,movieV2);
            close(vid);
        end
        
    end
end

