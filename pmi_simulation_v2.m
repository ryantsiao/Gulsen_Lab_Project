
load('/Users/ryan/Downloads/Gulsen_Lab/mesh4225.mat');
dir='/Users/ryan/Downloads/Gulsen_Lab';
Save_dir='/Users/ryan/Downloads/Gulsen_Lab/Images/';
cd(dir);

%Initial parameters

mesh = mesh4225;
%plotmesh(mesh, 'n')
p=mesh.p; % Points (node coordinates), 2xN matrix

mua_ini = 0.01; % Absorption coefficient
mus_ini = 0.8;  % Scattering coefficient, mm
n_p = size(p, 2); % Number of points in the mesh
ua_ini = mua_ini * ones(n_p, 1);
us_ini = mus_ini * ones(n_p, 1);

% PMI heating parameter
rho=4.2e-3;
h=3e-5;
contk=0.58e-3;

dt=1; % start time, time increments? 
Nt=8; Nt_on=8; % time it runs, NT_on is how long the laser is on

Frame_duration=2; % time increment collections (1-8,9-16)
num_frames = Nt_on/Frame_duration;
Frame=1; % time increment collection of interest

num_inclusions = 4;

sources = [1]; %Triangle IDs



PhotonHomo=simulation_forward_DOT_ryan(mesh,ua_ini,us_ini,sources);

THomo = AI_heatequation_Foward_ryan(mesh,ua_ini,us_ini,sources,rho,h,contk,dt,Nt,Nt_on);
TmeanHomo=mean(THomo(:,((Frame_duration*(Frame-1)+1):(Frame_duration*Frame))),2);


%PlotResult(mesh,TmeanHomo,256,hot,1,1);

%tumor x and y

x1 = -7;
y1 = 0;

% Compute distances to all nodes
distances = sqrt((mesh.p(1, :) - x1).^2 + (mesh.p(2, :) - y1).^2);
% Get index of closest node
[~, node.n1] = min(distances);


x2 = -3;
y2 = 0;

distances = sqrt((mesh.p(1, :) - x2).^2 + (mesh.p(2, :) - y2).^2);
[~, node.n2] = min(distances);

x3 = 3;
y3 = 0;

distances = sqrt((mesh.p(1, :) - x3).^2 + (mesh.p(2, :) - y3).^2);
[~, node.n3] = min(distances);

x4 = 7;
y4 = 0;

distances = sqrt((mesh.p(1, :) - x4).^2 + (mesh.p(2, :) - y4).^2);
[~, node.n4] = min(distances);


inclusion1 = find(((p(1,:)-x1).^2+(p(2,:)-y1).^2) <= 0.36^2);
inclusion2 = find(((p(1,:)-x2).^2+(p(2,:)-y2).^2) <= 0.36^2);
inclusion3 = find(((p(1,:)-x3).^2+(p(2,:)-y3).^2) <= 0.36^2);
inclusion4 = find(((p(1,:)-x4).^2+(p(2,:)-y4).^2) <= 0.36^2);

%inclusion = 500;
 ua_true = ua_ini;
 ua_true(inclusion1) = mua_ini*3;
 ua_true(inclusion2) = mua_ini*3;
 ua_true(inclusion3) = mua_ini*3;
 ua_true(inclusion4) = mua_ini*3;

%%For Troubleshooting
% figure;
% plot(p(1,:), p(2,:), 'k.'); hold on;
% plot(x, y, 'ro', 'MarkerSize', 10, 'LineWidth', 2); %inclusion center
% title('Node positions and target inclusion center');
% xlabel('x'); ylabel('y'); axis equal;




%sourcecord1{1}=mesh.p(:,1)';




Photon=simulation_forward_DOT_ryan(mesh,ua_ini,us_ini,sources);

T = AI_heatequation_Foward_ryan(mesh,ua_true,us,sources,rho,h,contk,dt,Nt,Nt_on);
%Tmean=mean(T(:,((Frame_duration*(Frame-1)+1):(Frame_duration*Frame))),2);
T_true=T(:,3);

%PlotResult(mesh,Tmean,256,hot,1,1);

Photon_diff = PhotonHomo - Photon;

Heat_diff_mean = Tmean - TmeanHomo;



img=PlotResult(mesh,Heat_diff_mean,256,hot,1,1);

set(gca, 'Color', [0 0 0]);

percent_diff = (PhotonHomo - Photon)./PhotonHomo.*100;

avg_percent_diff_1 = mean(percent_diff(inclusion1), 'omitnan');
avg_percent_diff_2 = mean(percent_diff(inclusion2), 'omitnan');
avg_percent_diff_3 = mean(percent_diff(inclusion3), 'omitnan');
avg_percent_diff_4 = mean(percent_diff(inclusion4), 'omitnan');

avg_values = [avg_percent_diff_1, avg_percent_diff_2, avg_percent_diff_3, avg_percent_diff_4];

% Bar plot
figure;
bar(avg_values);
title('Average Percent Difference per Tumor Inclusion');
ylabel('Average Percent Difference (%)');
xticks(1:4);
xticklabels({'Tumor 1', 'Tumor 2', 'Tumor 3', 'Tumor 4'});
grid on;

all_absorbers_Homo = zeros(num_frames, num_inclusions );
all_absorbers_incl = zeros(num_frames,num_inclusions);

for inclusion = 1:num_inclusions
    for frame = 1:num_frames %frames, starts at 1

        %TmeanHomoFrame=mean(THomo(:,((Frame_duration*(frame-1)+1):(Frame_duration*frame))),2);
        %PlotResult(mesh,TmeanHomoFrame,256,hot,1,1);

        %TmeanFrame=mean(T(:,((Frame_duration*(frame-1)+1):(Frame_duration*frame))),2);
        %PlotResult(mesh,TmeanFrame,256,hot,1,1);

        %Heat_diff_mean_Frame = TmeanFrame - TmeanHomoFrame;
        %PlotResult(mesh,Heat_diff_mean_Frame,256,hot,1,1);

        frame_mean_Homo=mean(THomo(node.(['n' num2str(inclusion)]),((Frame_duration*(frame-1)+1):(Frame_duration*frame))));
        all_absorbers_Homo(frame,inclusion) = frame_mean_Homo;

        frame_mean_incl=mean(T(node.(['n' num2str(inclusion)]),((Frame_duration*(frame-1)+1):(Frame_duration*frame))));
        all_absorbers_incl(frame,inclusion) = frame_mean_incl;
    end
end

disp(all_absorbers_Homo)
disp(all_absorbers_incl)

frames = 1:num_frames;
figure;

threshold = 0.1;

for i = 1:num_inclusions
    subplot(1, num_inclusions, i);  
    
    plot(frames, all_absorbers_Homo(:, i), '-o', 'LineWidth', 2); hold on;
    plot(frames, all_absorbers_incl(:, i), '-s', 'LineWidth', 2);

    title(sprintf('Inclusion %d', i));
    xlabel('Frame (10s)');
    ylabel('Mean Temp (C)');
    legend('Homo', 'Inclusion');
    grid on;


    temp_diff = all_absorbers_incl(:, i) - all_absorbers_Homo(:, i);
    
    % Find the first frame where the difference is >= 0.1
    x_thresh = find(temp_diff >= threshold, 1);
    

    xlim([1 num_frames]);
    xl = [1 num_frames];
    yl = ylim;
    
    % If threshold frame found, shade the regions
    if ~isempty(x_thresh)
        % Shade frames before threshold: Not Detectable by MRI (red)
        fill([xl(1), x_thresh-0.5, x_thresh-0.5, xl(1)], ...
             [yl(1), yl(1), yl(2), yl(2)], ...
             [1 0.6 0.6], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
        
        % Shade frames at and after threshold: Detectable by MRI (light green)
        fill([x_thresh-0.5, xl(2), xl(2), x_thresh-0.5], ...
             [yl(1), yl(1), yl(2), yl(2)], ...
             [0.6 1 0.6], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    end


    title(sprintf('Inclusion %d', i));
    xlabel('Frame (2s)');
    ylabel('Mean Temp (C)');
    legend('Homo', 'Inclusion');
    grid on;
                

                
end

sgtitle('Homogeneous vs Inhomogeneous Temperature per Inclusion');

%PlotResult(mesh,percent_diff,256,hot,1,1);

 %% Inverse problem
T_predict = AI_heatequation_Foward_ryan(mesh,ua_ini,us,sources,rho,h,contk,dt,Nt,Nt_on);
T_predict = T_predict(:,3);

fprintf('Calculating the Jacobians\n')
tic
Jaco=adjointjacobian_heat_standard(mesh,ua_ini,us,T_predict,sources,rho,h,contk,dt,Nt,Nt_on);
toc
fprintf(':) :) :) Calculating the Jacobians DONE :) :) :)\n')


% Start Reco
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
xxx=zeros(n_p,1,maxiteration);


% Flux residual
flux_res=(T_true-T_predict);
residual_0=sum((flux_res).^2);
residual(1)=residual_0;
% Gradient
g=Jaco'*flux_res;
%[~,~,g1]=plotresult_DOT(mesh,log(g),1);

gradient(1)=max(abs(g));
found=(gradient(1)<=epsilon1);

c=2;
W=Jaco'*Jaco;
lambda_ini=0.01;
lambda=lambda_ini*max(diag(W));
damp(1)=lambda;

fprintf('Starting the iterative reconstruction\n')
% step 5: Levenberg-Marquardt %%%%
while iteration < maxiteration
    delta_x = (W + lambda * eye(size(W,1))) \ g;
    ua_new = ua + delta_x;
    ua_new(ua_new < 0) = mua_ini;

    fprintf('Iteration %d\n', iteration);
    fprintf('Solving the forward problem\n');
    T_predict = AI_heatequation_Foward_ryan(mesh, ua_new, us, sources, rho, h, contk, dt, Nt, Nt_on);
    T_predict = T_predict(:, 3);

    flux_res = T_true - T_predict;
    residual_n = sum(flux_res.^2);

    rho_test = (residual_0 - residual_n) / (delta_x' * (lambda * delta_x + g));
    
    if rho_test > 0
        fprintf('Solution accepted at iteration %d, rho = %g\n', iteration, rho_test);
        iteration = iteration + 1;
        residual_0 = residual_n;
        ua = ua_new;  % update absorption estimate

        pp = pp + 1;
        nnn(pp) = iteration;
        xxx(:, :, pp) = ua;
        residual2(pp) = residual_0;
        gradient2(pp) = max(abs(g));
        damp2(pp) = lambda;

        % Display updated absorption
        figure(1);
        subplot(2,3,4);
        plotresult_DOT(mesh, ua, 1);
        drawnow;

        % Recalculate Jacobian at updated ua
        fprintf('Calculating the Jacobian at iteration %d\n', iteration);
        tic;
        Jaco = adjointjacobian_heat_standard(mesh, ua, us, T_predict, sources, rho, h, contk, dt, Nt, Nt_on);
        toc;

        W = Jaco' * Jaco;

        % Update lambda parameter
        lambda = lambda * max(1/3, 1 - (2 * rho_test - 1)^3);
        fprintf('Updated lambda: %g\n', lambda);

        c = 2;

        % Update gradient at new estimate
        g = Jaco' * flux_res;
    else
        % Reject step: increase lambda
        lambda = c * lambda;
        fprintf('Step rejected, updated lambda: %g\n', lambda);
        c = 2 * c;
    end

    % Store residuals, gradients, lambda for plotting / diagnostics
    residual(iteration) = residual_0;
    gradient(iteration) = max(abs(g));
    damp(iteration) = lambda;
end