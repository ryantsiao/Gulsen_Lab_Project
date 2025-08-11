function [X_x]=simulation_forward_DOT(mesh,ua,us,temp,lighten,source,sourcecord)
%%%% step1: mesh %%%%
flag=1;% 1: uniform light source, 2: gaussian light source
p=mesh.p;
e=mesh.e;
t=mesh.t;
% lightarea=mesh.source(5);
Intensity=lighten;
% l_s=length(lightarea);
n_p=size(p,2);           %number of nodes
n_t=size(t,2);    %number of triangles
n_e=size(e,2);            %number of edges



%%%%%%%%%%%%%%%%%%%%%%%
%%%% step3: phantom   %%%%

%%%% step4: other parameters %%%%

kappa=1./(3*(ua+us));%kappa
%kappa_m=1./(3*(ua_m+us_m));%kappa
%%%%%%%%%% the end %%%%%%%%%%%%%%
%%%% step5: global LHS matrix %%%%
vs_s=mesh.vs_s;
vs_m=mesh.vs_m;
vs_f=mesh.vs_f;
vs_ss=mesh.vs_ss;
vs_e=mesh.vs_e;

index=1.4;%refractive index of medium
c=3*10^5/index;%speed of light(mm/us)
A_x=sparse(n_p,n_p);                    %LHS of global matrix
%A_m=sparse(n_p,n_p);                    %LHS of global matrix
tt=[];
S_X=zeros(3,3,n_t);
parfor i=1:n_t
    stiff=vs_s(i).v;
    mass=vs_m(i).v;
    %frequency=vs_f(i).v;
    %s_x=stiff*(kappa(t(1,i))+kappa(t(2,i))+kappa(t(3,i)))+mass(:,:,1)*ua(t(1,i))+mass(:,:,2)*ua(t(2,i))+mass(:,:,3)*ua(t(3,i));%+...
    S_X(:,:,i)=stiff*(kappa(t(1,i))+kappa(t(2,i))+kappa(t(3,i)))+mass(:,:,1)*ua(t(1,i))+mass(:,:,2)*ua(t(2,i))+mass(:,:,3)*ua(t(3,i));%+...
end
for i=1:n_t
    for j=1:3
        for k=1:3
            A_x(t(j,i),t(k,i))=A_x(t(j,i),t(k,i))+S_X(j,k,i);
        end
    end
end

ee=[];
Q=zeros(2,2,n_e);
parfor i=1:n_e
    Q(:,:,i)=vs_e(i).v;
end
for i=1:n_e
    for j=1:2
        for k=1:2
            A_x(e(j,i),e(k,i))=A_x(e(j,i),e(k,i))+Q(j,k,i);
        end
    end
end
%%%%%%%%%% the end %%%%%%%%%%%%%%
%%%% step6: the direct source %%%%

B_x=zeros(n_p,1);
% % B(4)=1;
% sou=zeros(n_p,1);
% for ii=1:l_s;
%     sou(e(1,lightarea(ii)))=1*Intensity(ii);
% end
% 
n_patter=length(source);

sou=zeros(n_p,1);
%sou([4124 4226])=1;
for i_pn=1:n_patter
    l_s=length(temp{i_pn});
    for i_s=1:l_s
        tt(1,:)=p(:,t(1,source{i_pn}(i_s)));
        tt(2,:)=p(:,t(2,source{i_pn}(i_s)));
        tt(3,:)=p(:,t(3,source{i_pn}(i_s)));
        %element load matrix for "f"
        B=zeros(n_p,1);
        linear=coeff_abc_2(tt);
        for i=1:3
            u=zeros(3,1);
            u(i)=1;
            B(t(i,source{i_pn}(i_s)))=[1 sourcecord{i_pn}(i_s,1) sourcecord{i_pn}(i_s,2)]*...
                linear*u;
        end
        for jj=1:3
            sou(t(jj,source{i_pn}(i_s)))=sou(t(jj,source{i_pn}(i_s)))+B(t(jj,source{i_pn}(i_s)))*Intensity{i_pn}(i_s);
        end
    end
end

%
S_X=zeros(3,n_t);
parfor i=1:n_t
    frequency=vs_f(i).v;
    S_X(:,i)=frequency(:,1)*sou(t(1,i))+frequency(:,2)*sou(t(2,i))+frequency(:,3)*sou(t(3,i));
end
for i=1:n_t
    %for j=1:3
        B_x(t(1:3,i))=B_x(t(1:3,i))+S_X(:,i);
    %end
end
X_x=A_x\B_x;
end


%%%%%%%%%% the end %%%%%%%%%%%%%%