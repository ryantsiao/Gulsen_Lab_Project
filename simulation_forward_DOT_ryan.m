function [X_x]=simulation_forward_DOT_ryan(mesh,ua,us,sources)

%%%% step1: mesh %%%%
p=mesh.p;
e=mesh.e;
t=mesh.t;
%Intensity=lighten;
% l_s=length(lightarea);
n_p=size(p,2);           %number of nodes
n_t=size(t,2);    %number of triangles
n_e=size(e,2);            %number of edges


kappa=1./(3*(ua+us));%kappa
vs_s=mesh.vs_s;
vs_m=mesh.vs_m;
vs_f=mesh.vs_f;
vs_ss=mesh.vs_ss;
vs_e=mesh.vs_e;

index=1.4;%refractive index of medium
c=3*10^5/index;%speed of light(mm/us)
A_x=sparse(n_p,n_p);                    %LHS of global matrix
tt=[];
S_X=zeros(3,3,n_t);
parfor i=1:n_t
    stiff=vs_s(i).v;
    mass=vs_m(i).v;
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


B_x=zeros(n_p,1);

for i = 1:length(sources)
    tID = sources(i);
    B_x(tID)=1;
end


X_x=A_x\B_x;