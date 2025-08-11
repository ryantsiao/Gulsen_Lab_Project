function Jaco=adjointjacobian_heat_standard(mesh,ua,us,flux,sources,rho,h,contk,dt,Nt,Nt_on)
% Calculate the PMI Jacobian according to the standard way
% Author: Dr. Farouk Nouizi
% Date: 3/14/2019
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta=min(ua)/10;
if delta<=0
    delta=0.0001;
end

p=mesh.p; % the mesh coordinates
n_p=size(p,2);  %number of nodes

Jaco=zeros(n_p,n_p);
parfor i_p=1:n_p
    change=zeros(n_p,1);
    change(i_p)=delta;
    newua=ua+change;
    temp_flux=AI_heatequation_Foward_ryan(mesh,newua,us,sources,rho,h,contk,dt,Nt,Nt_on);
    temp_flux1=temp_flux(:,3);
    Jaco(:,i_p)=(temp_flux1-flux)/delta;
 
end
end