function [T_flux]=AI_heatequation_Foward(mesh,ua,us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on)
%%%% step1: Mesh Property %%%%
%close all
p=mesh.p;
e=mesh.e;
t=mesh.t;
n_p=size(p,2);           %number of nodes
n_t=size(t,2);    %number of triangles
n_e=size(e,2);
%%%%%%%%%%%%%%%%%%%%%%%
% temp: the index of all the boundary nodes in a group of illuminated area
% lighten: the values of the gaussian on the nodes of intrest
% source: index of the triangle containing the node of intrset
% sourcecord: the real coordinates of the source node
[temp lighten source sourcecord]=SouceDistribution(mesh,theta,Middle);
l_pn=length(Middle);
parfor kk=1:l_pn
    lighten{kk}=lighten{kk}.*level(kk);
end
%%%%%%%%%%%%%%%%%%%%%%%
%% step2: phantom   %%%%7
% ua=coarse2fine_2(mesh,x);
[Photon]=simulation_forward_DOT(mesh,ua,us,temp,lighten,source,sourcecord);
%[xaxis,yaxis,im_photon]=plotresult_DOT(mesh,Photon,1);
%dt=1; %simulation step
%Nt=160; Nt_on=160;
%% heat property of the phantom
contk=contk*ones(1,n_p);%((0.58e-3))*ones(1,n_p); % k, heat diffisitivity, describes heat transfer in space
rho=rho*ones(1,n_p)*2/dt;%(4.2e-3)*ones(1,n_p)*2/dt; %p*c, density times heat capacity, this term describes the heat transport in time
%% assemble LHM
vs_s=mesh.vs_s;
vs_m=mesh.vs_m;
% vs_f=mesh.vs_f;
vs_e=mesh.vs_e;

temp_k=n_t*9+n_e*4;% the size of "row", "column" and "ss"
temp_m=n_t*9;% the size of "row", "column" and "ss"
row_k=ones(temp_k,1);column_k=ones(temp_k,1);ss_k=zeros(temp_k,1);
row_m=ones(temp_m,1);column_m=ones(temp_m,1);ss_m=zeros(temp_m,1);
ind_k=0;ind_m=0;
S_K=zeros(3,3,n_t);
S_M=zeros(3,3,n_t);
parfor i=1:n_t % volume integral
    stiff=vs_s(i).v;
    mass=vs_m(i).v;
    S_K(:,:,i)=stiff*(contk(t(1,i))+contk(t(2,i))+contk(t(3,i)));%sus{i}*kappa(i)+a(i)*sf*(ua(i)+w); % s: local matrix for "A"
    S_M(:,:,i)=mass(:,:,1)*rho(t(1,i))+mass(:,:,2)*rho(t(2,i))+mass(:,:,3)*rho(t(3,i));%sus{i}*kappa(i)+a(i)*sf*(ua(i)+w); % s: local matrix for "A"
end
for i=1:n_t
    for j=1:3
        for k=1:3
            ind_k=ind_k+1;
            ind_m=ind_m+1;
            row_k(ind_k)=t(j,i);column_k(ind_k)=t(k,i);ss_k(ind_k)=S_K(j,k,i);
            row_m(ind_m)=t(j,i);column_m(ind_m)=t(k,i);ss_m(ind_k)=S_M(j,k,i);
        end
    end
end
Q=zeros(2,2,n_e);
parfor i=1:n_e % boundary integral
    Q(:,:,i)=h*vs_e(i).v;
end
for i=1:n_e
    for j=1:2
        for k=1:2
            ind_k=ind_k+1;
            row_k(ind_k)=e(j,i);column_k(ind_k)=e(k,i);ss_k(ind_k)=ss_k(ind_k)+Q(j,k,i);% to be verified ss_k=ss_k+Q
        end
    end
end
A_k=sparse(row_k,column_k,ss_k);
A_m=sparse(row_m,column_m,ss_m);

%
%
% A_k=sparse(n_p,n_p);                    %LHS of global matrix
% A_m=sparse(n_p,n_p);                    %LHS of global matrix
% for i=1:n_t
%     stiff=vs_s(i).v;
%     mass=vs_m(i).v;
%     s_k=stiff*(contk(t(1,i))+contk(t(2,i))+contk(t(3,i)));%+frequency*ua(t(i));
%     s_m=mass(:,:,1)*rho(t(1,i))+mass(:,:,2)*rho(t(2,i))+mass(:,:,3)*rho(t(3,i));%*rho(i);
%     for j=1:3
%         for k=1:3
%             A_k(t(j,i),t(k,i))=A_k(t(j,i),t(k,i))+s_k(j,k);
%             A_m(t(j,i),t(k,i))=A_m(t(j,i),t(k,i))+s_m(j,k);
%         end
%     end
% end
% for i=1:n_e
%         q=h*vs_e(i).v;
%     for j=1:2
%         for k=1:2
%             A_k(e(j,i),e(k,i))=A_k(e(j,i),e(k,i))+q(j,k);
%         end
%     end
% end
%% heat source RHM
B_x=zeros(n_p,1);
S_X=zeros(3,n_t);
parfor i=1:n_t
    mass=vs_m(i).v;
    s_s=mass(:,:,1)*Photon(t(1,i))+mass(:,:,2)*Photon(t(2,i))+mass(:,:,3)*Photon(t(3,i));
    S_X(:,i)=(s_s(:,1)*ua(t(1,i))+s_s(:,2)*ua(t(2,i))+s_s(:,3)*ua(t(3,i)));
end
for i=1:n_t
    %for j=1:3
    B_x(t(1:3,i))=B_x(t(1:3,i))+S_X(:,i);
    %end
end

%% solve it
T=zeros(n_p,Nt);
for jj=1:Nt
    %     jj
    Q_temp=zeros(n_p,1);
    if jj<=Nt_on
        Q_temp=Q_temp+B_x;
    end
    T(:,jj+1)=(A_m+A_k)\(Q_temp-(A_k-A_m)*T(:,jj));% - -
    %     kareT(:,:,jj)=plotresult_DOT(mesh, T(:,jj+1),1);
end
T_flux=T;%(:,time);
%T_flux=mean(T(:,time),2);
% T_flux=zeros(n_p,1);
% %% 8 secs frame average, 9 frames total
% for i=2:2
%     ForwT=T(:,((8*(i-1)+1):4+(8*(i)))); %20th heating frame. (simulation 153secs~160secs)
%     T_flux(:,1)=mean(ForwT,2);
% end

end



