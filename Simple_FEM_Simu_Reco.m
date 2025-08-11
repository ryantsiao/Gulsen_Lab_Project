clear all
close all

% Load the measurements
load('/Users/ryan/Downloads/Gulsen_Lab/meas_flux.mat');
meas_1=meas_flux;
meas_2=meas_flux;
meas_3=meas_flux;
measure=[meas_1;meas_2;meas_3]; %(nb_lumbda x N,1) Measurements at all wavelengths
fprintf('Measurements loaded\n')

% loading the mesh
load('/Users/ryan/Downloads/Gulsen_Lab/mesh4225.mat');
mesh=mesh4225;
fprintf('Mesh loaded\n')

source_ind=742;
mesh.newe=[1 mesh.p(1,source_ind) mesh.p(2,source_ind) 1];
% figure
% plotmesh(mesh,'s')

p=mesh.p;
t=mesh.t;
n_p=size(p,2);

% PMI optics parameters
% Initial concentrations
Extinction_coeff=[5 1;3 3;1 5];
nb_dyes=size(Extinction_coeff,2);
Concentration_ini=0.001666666666666666666*ones(n_p,nb_dyes);

mua_ini=0.01;
ua(:,1)=mua_ini*ones(n_p,1);
ua(:,2)=mua_ini*ones(n_p,1);
ua(:,3)=mua_ini*ones(n_p,1);

mus_ini=0.8;
us=mus_ini*ones(n_p,1);


% PMI heating parameter
rho=4.2e-3;
h=3e-5;
contk=0.58e-3;

% runForw parameter
level=1;
theta=0;
Middle=1;

%Forward
dt=1; %simulation step
Nt=160; Nt_on=160;

ua_real1=ua(:,1);
C_real_1=Concentration_ini(:,1);
C_real_2=Concentration_ini(:,2);
% Add inclusion************************************************************
for i=1:n_p
    if ((p(1,i)-0)^2+(p(2,i)-6)^2)<=3^2
%         ua_real1(i)=ua(i)*2;
        C_real_1(i)=Concentration_ini(i,1)*2;
        C_real_2(i)=Concentration_ini(i,2)*2;
    end
end
figure
[~,~,C_real1]=plotresult_DOT(mesh,C_real_1,1);
figure
[~,~,C_real2]=plotresult_DOT(mesh,C_real_2,1);
close all
% %**************************************************************************
fprintf('Solving the forward problem\n')
% Forward
tic
flux_1=heatequation_Foward(mesh,ua(:,1),us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
flux_2=flux_1;
flux_3=flux_1;
toc
flux=[flux_1;flux_2;flux_3];
fprintf(':) :) :) Solving the forward problem DONE :) :) :)\n')

% Jacobian
fprintf('Calculating the Jacobians\n')
tic
Jaco_1=adjointjacobian_heat_standard(mesh,ua(:,1),us,flux_1,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
Jaco_2=Jaco_1;
Jaco_3=Jaco_1;
toc
fprintf(':) :) :) Calculating the Jacobians DONE :) :) :)\n')
%[xaxis,yaxis,Jaco500]=plotresult_DOT(mesh,Jaco_1(:,500),1);

% Building the multi-wavelength Jacobian
fprintf('Building the multiwavelength Jacobian\n')
Jaco_mWL_1=kron(Jaco_1,Extinction_coeff(1,:));
Jaco_mWL_2=kron(Jaco_2,Extinction_coeff(2,:));
Jaco_mWL_3=kron(Jaco_3,Extinction_coeff(3,:));
Jaco_mWL=[Jaco_mWL_1; Jaco_mWL_2; Jaco_mWL_3];
fprintf(':) :) :) Building the multiwavelength Jacobian DONE :) :) :)\n')

% Start Reco
x=Concentration_ini;
iteration=1;
pp=0;
maxiteration=15;
epsilon1=10^(-20);
epsilon2=10^(-20);

nnn=zeros(1,maxiteration);
residual=zeros(1,maxiteration);
gradient=zeros(1,maxiteration);
damp=zeros(1,maxiteration);
residual2=zeros(1,maxiteration);
gradient2=zeros(1,maxiteration);
damp2=zeros(1,maxiteration);
xxx=zeros(n_p,nb_dyes,maxiteration);



% Flux residual
flux_res=(measure-flux);
residual_0=sum((flux_res).^2);
residual(1)=residual_0;
% Gradient
g=Jaco_mWL'*flux_res;
%[~,~,g1]=plotresult_DOT(mesh,log(g),1);

gradient(1)=max(abs(g));
found=(gradient(1)<=epsilon1);

c=2;
W=Jaco_mWL'*Jaco_mWL;
lambda_ini=0.01;
lambda=lambda_ini*max(diag(W));
damp(1)=lambda;

fprintf('Starting the iterative reconstruction\n')
% step 5: Levenberg-Marquardt %%%%
while iteration<maxiteration
    % Calculating the concentration update, delta_x is a (n_p*nb_dyes,1) vector. The values are [c1_1 c2_1 ...c1_n_p c2_n_p] 
    delta_x=((W+lambda*eye(size(W,1)))\(g));
    x_new=x+reshape(delta_x',nb_dyes,n_p)';%delta_x need to be reshaped before adding it to x
    x_new(x_new<0)=Concentration_ini(x_new<0);
    
    %%%% residual from new estimate %%%%
    % Forward
    fprintf('Iteration %d\n',iteration)
    fprintf('Solving the forward problem 1\n')
    ua_new=concentration2mua(x_new,Extinction_coeff);
    flux_1=heatequation_Foward(mesh,ua_new(:,1),us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
    fprintf('Solving the forward problem 2\n')
    flux_2=heatequation_Foward(mesh,ua_new(:,2),us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
    fprintf('Solving the forward problem 3\n')
    flux_3=heatequation_Foward(mesh,ua_new(:,3),us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
    flux=[flux_1;flux_2;flux_3];
    
    % Flux residual
    flux_res=(measure-flux);
    residual_n=sum((flux_res).^2);
    % Test on solution
    rho_test=(residual_0-residual_n)/(delta_x'*(lambda*delta_x+g));
    if rho_test>0 % Accept solution
        fprintf('The solution at iteration %d is accepted, rho = %d\n',iteration,rho_test)
        iteration=iteration+1;
        x=x_new;
        
        residual_0=residual_n;
        pp=pp+1;
        nnn(pp)=iteration;
        xxx(:,:,pp)=x;
        residual2(pp)=residual_0;
        gradient2(pp)=max(abs(g));
        damp2(pp)=lambda;
        
        % Display
        figure
        subplot(2,3,1);[~,~,C1]=plotresult_DOT(mesh,x(:,1),1);
        subplot(2,3,2);[~,~,C2]=plotresult_DOT(mesh,x(:,2),1);
        subplot(2,3,3);plot(C_real1(:,101),'-o');hold on;plot(C1(:,101));plot(C_real2(:,101),'-or');plot(C2(:,101),'r');hold off
        subplot(2,3,4);plotresult_DOT(mesh,ua_new(:,1),1);
        subplot(2,3,5);plotresult_DOT(mesh,ua_new(:,2),1);
        subplot(2,3,6);plotresult_DOT(mesh,ua_new(:,3),1);
        pause(0.25)
        % New Jacobian
        fprintf('Calculating the Jacobians %d\n', iteration)
        tic
        fprintf('Jacobian 1\n')
        Jaco_1=adjointjacobian_heat_standard(mesh,ua_new(:,1),us,flux_1,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
        fprintf('Jacobian 2\n')
        Jaco_2=adjointjacobian_heat_standard(mesh,ua_new(:,2),us,flux_2,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
        fprintf('Jacobian 3\n')
        Jaco_3=adjointjacobian_heat_standard(mesh,ua_new(:,3),us,flux_3,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
        toc
        % Building the multi-wavelength Jacobian
        clear Jaco_mWL_1 Jaco_mWL_2 Jaco_mWL_3 Jaco_mWL
        Jaco_mWL_1=kron(Jaco_1,Extinction_coeff(1,:));
        Jaco_mWL_2=kron(Jaco_2,Extinction_coeff(2,:));
        Jaco_mWL_3=kron(Jaco_3,Extinction_coeff(3,:));
        Jaco_mWL=[Jaco_mWL_1; Jaco_mWL_2; Jaco_mWL_3];
        fprintf(':) :) :) Building the multiwavelength Jacobian DONE :) :) :)\n')

        W=Jaco_mWL'*Jaco_mWL;
        % Lambda update
        lambda=lambda*max(1/3,1-(2*rho-1)^3);
        fprintf('lambda =  %d\n', lambda)
        c=2;
        % New Gradient
        g=Jaco_mWL'*flux_res;
    else % Reject solution
        lambda=c*lambda;
        fprintf('lambda =  %d\n', lambda)
        c=2*c;
    end
    residual(iteration+1)=residual_0;
    gradient(iteration+1)=max(abs(g));
    max(abs(g))
    damp(iteration+1)=lambda;
end






