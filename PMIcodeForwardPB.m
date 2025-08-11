% This code is used to generate temperature maps for AI
clear all
close all

%% load the mesh
% % Rajas PC
% load('G:\My Drive\MS - UCI\Research\Documents\Repos\Repos\PMICodeForAI_2021\mesh4225.mat');
% Save_dir='G:\My Drive\MS - UCI\Research\Documents\Repos\Repos\PMICodeForAI_2021\Data Generation';
% Farouk PC
load('/Users/ryan/Downloads/Gulsen_Lab/mesh4225.mat');
dir='/Users/ryan/Downloads/Gulsen_Lab'
Save_dir='/Users/ryan/Downloads/Gulsen_Lab/Images/';
cd(dir);

mesh = mesh4225;
figure
plotmesh(mesh, 'n')


% Sources index
s_ind=[1 2 3 4];%s_ind=[360 852 351 11];

mesh.newe = zeros(max(s_ind) + 1, 4);
for i=1:length(s_ind)
    idx = s_ind(i);
    mesh.newe(s_ind(i),:) = [1 mesh.p(1,s_ind(i)) mesh.p(2,s_ind(i)) 1];
end

% Two rows, one for x and y coordinates. 
p=mesh.p; % Points (node coordinates), 2xN matrix
t=mesh.t; % 3xN, each column is 3 nodes that make up a triangle in mesh
n_p=size(p,2); % number of nodes

%% parameters
% PMI optics parameters
mua_ini=0.01; % for background %length inverse
ua=mua_ini*ones(n_p,1); %absorption coefficient
mus_ini=0.86; % for background
us=mus_ini*ones(n_p,1); %scattering coefficient

% PMI heating parameter
rho=4.2e-3;
h=3e-5;
contk=0.58e-3;

% source parameter
level=[1 1 1 1]; % Power
theta=[0 0 0 0]; % Width of the laser beam, zero means collimated
Middle=[1 2 3 4];%Middle=[11 360 852 351]; % center of the beam (number is node)
 
%Forward parameters
dt=1; % start time, time increments? 
Nt=20; Nt_on=20; % time it runs, NT_on is how long the laser is on
% Alpha=1.5:0.5:8; %% start 0.5 instead.. absoprtion coeff variable 14 numbers


Frame_duration=8; % time increment collections (1-8,9-16)
Frame=2; % time increment collection of interest


%% generate temperature maps by changing mua for each node
% homogeneous case
% Thomo=heatequation(mesh,h,contk,rho,theta,Middle,level,ua,us,Nt,Nt_on,dt,0);                   
Thomo=AI_heatequation_Foward(mesh,ua,us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on); % simulates heat evolution, nodes are rows and timesteps are NT
PlotResult(mesh,Thomo(:,11),256,hot,1,1); % 
TmeanHomo=mean(Thomo(:,((Frame_duration*(Frame-1)+1):(Frame_duration*Frame))),2); % Averages temperature over frame

%% generate temperature maps with inclusion
% homogeneous case
%cd('C:\Users\Maha\Desktop\MATLAB');
%Thomo=heatequation(mesh,h,contk,rho,theta,Middle,level,ua,us,Nt,Nt_on,dt,0);
Thomo=AI_heatequation_Foward(mesh,ua,us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on);
TmeanHomo=mean(Thomo(:,((Frame_duration*(Frame-1)+1):(Frame_duration*Frame))),2);
% % Rajas PC
% SavingDir=['G:\My Drive\MS - UCI\Research\Documents\DATASET\Multiple Inclusions Data\Circle\Radius_1.75_2.5\'];mkdir(SavingDir);
% Farouk PC
Beta=linspace(1.5,4,4);%2:2:8;

% rows are number of mesh nodes, columns are different simulation of tumor
% absorption
TTAllmua=zeros(n_p,length(Beta)); % Temperature difference maps
TTAllmua_org=zeros(n_p,length(Beta)); % raw temp data
muaAll=zeros(n_p,length(Beta)); % absorption coefficient map
TTnorm=zeros(n_p,length(Beta)); % normalized TTALmua map
muaNorm=zeros(n_p,length(Beta)); % normalized absorption map
TTnormMatrix=zeros(n_p,length(Beta)); % 
NodeNum=[]; % mesh nodes in inclusion
% Change optical properties for one inclusion *****************************
count = 0; % 
for x=-8:1:8 % both x any y define a square tumor
    for y=-5:1:5
        count = count + 1;
        cd(Save_dir);
        mkdir(['IncX=' int2str(x) 'Y=' int2str(y)]); %%
        clear NodeNum
        NodeNum=unique([find(((p(1,:)-x).^2+(p(2,:)-y).^2) <= 1.75^2) find(((p(1,:)+x).^2+(p(2,:)+y).^2) <= 2.5^2)]); % Finds node points in mesh that are inside circle of radius 1.75, centered at x,y and 2,5, centered at -x,-y
        for j=1:length(Beta) % for each 
            clear ua
            ua = mua_ini*ones(n_p,1); % sets matrix to baseline
%             clear NodeNum
%             NodeNum=[];
%             for i=1:n_p
%                 if ((p(1,i)-x)^2+(p(2,i)-y)^2) <= 1.75^2 || ((p(1,i) + x)^2+(p(2,i) + y)^2) <= 2.5^2
%                 %if ((p(1,i)-x)^2/4+(p(2,i)-y)^2/0.25) <= 1
%                     ua(i)=mua_ini*Beta(j);
%                     NodeNum=[NodeNum i];
%                 end
%             end
            % Forward problem
            %cd('C:\Users\Maha\Desktop\MATLAB');
%             T = heatequation(mesh,h,contk,rho,theta,Middle,level,ua,us,Nt,Nt_on,dt,0);
            cd(dir);
            ua(NodeNum)=mua_ini*Beta(j); % scales up absorption value for inclusion nodes, j is index of multiplier
            T = AI_heatequation_Foward(mesh,ua,us,level,theta,Middle,rho,h,contk,dt,Nt,Nt_on); %runs forward equation with altered uas, creates temp matrix
            Tmean = mean(T(:,((Frame_duration*(Frame-1)+1):(Frame_duration*Frame))),2); %Calculates mean of time frame along 2nd dimentsion (columns)
            % take the difference
            TT = Tmean - TmeanHomo;
            TT(TT<0) = 0;
            TTAllmua(:,j) = TT;
            TTAllmua_org(:,j) = Tmean;
            muaAll(:,j) = ua;
            
        end

        % Normalization
        % Temp norm
        TTnorm=TTAllmua./max(max(TTAllmua));
        % mua norm
        muaAll(muaAll==mua_ini)=0;   %% make the background 0
        muaNorm=muaAll./max(max(muaAll));
        muaNorm2=muaAll./repmat(max(muaAll),size(muaAll,1),1);

        cd([Save_dir ['IncX=' int2str(x) 'Y=' int2str(y)]]);

        save NodeNum NodeNum 

        cd(dir);
        for k=1:length(Beta)
            % convert the result into matrix
            % Temp normalized
            [vq] = PlotResult(mesh,TTnorm(:,k),256,hot,1,0);
            vq(isnan(vq)) = -1;
            Temp=flipud(vq);
            imwrite(Temp,['Temp_', int2str(k), '.png']);
            
            [vq2] = PlotResult(mesh,TTAllmua_org(:,k),256,hot,1,0);
            vq2(isnan(vq2)) = -1;
            Temp_org=flipud(vq2);
            imwrite(Temp_org,['Temp_org_', int2str(k), '.png']);

            % mua normalized
            [vqc] = PlotResult(mesh,muaNorm(:,k),256,hot,1,0);
            vqc(isnan(vqc))=-1;
            Real=flipud(vqc);

            [vqc2] = PlotResult(mesh,muaNorm2(:,k),256,hot,1,0);
            vqc2(isnan(vqc2))=-1;
            Real2=flipud(vqc2);

            %Creates cell array with each column representing a multiplier
            data_T{1,k}=Temp;
            data_T{2,k}=Real;
            data_T{3,k}=mua_ini*Beta(k);
            data_T{4,k}=['IncX=' int2str(x) 'Y=' int2str(y)];
            data_T{5,k}=Temp_org;
            data_T{6,k}=Real2;
        end
        % save result
        cd([Save_dir  ['IncX=' int2str(x) 'Y=' int2str(y)]]);
        save data_T data_T
        %
        %              save(['Temp_', int2str(k), '.mat'],'Temp');
        %              save(['Real_', int2str(k), '.mat'],'Real');

    end
end

% Save homo map
[vq11] = PlotResult(mesh,TmeanHomo,256,hot,1,0);
vq11(isnan(vq11)) = -1;
Temp11=flipud(vq11);
imwrite(Temp11,['Temp_Homo.png']);
% *******************************************************************