function kare=plotresult_DOT_alex(mesh, data, flag)
p=mesh.p;
e=mesh.e;
t=mesh.t;
n_p=length(p);
% figure;
if flag==1
    %data=(data/(2.3*13*1000))*1e9;
    u=data;
    %u=1./(3*(data(1:n_p)));
    % need to set the image dimension in kare!!!
    kare =tri2grid(p,t,u,linspace(min(p(1,:)+0.2),max(p(1,:)-0.2),111), linspace(min(p(2,:)+0.2),max(p(2,:)-0.2),111));
            %kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),80), linspace(min(p(2,:)),max(p(2,:)),80));
            %kare(isnan(kare))=10;
            kare(isnan(kare))=min(u);
            %kare(isnan(kare))=;
            %kare(isnan(kare))=min(data);
            
            imagesc(kare);colorbar;
            
            set(colorbar,'FontSize', 20)
            axis xy;% axis tight;axis square; axis off;
            colormap hot;
            
elseif flag==2
    %data=data*1000;
    u=data((n_p+1):2*n_p);
    kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),256), linspace(min(p(2,:)),max(p(2,:)),256));
            %kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),80), linspace(min(p(2,:)),max(p(2,:)),80));
            %kare(isnan(kare))=0.003;
            %kare(isnan(kare))=max(data);
            %kare(isnan(kare))=;
            kare(isnan(kare))=max(u);
            imagesc(kare);colorbar;
            axis xy; axis tight;axis off; %axis square; axis off;
            colormap hot;
            

elseif flag==3
    %u=data(1:n_p);
    %u=(u/(2.3*13*1000))*1e9;
    u=1./(3*(data(1:n_p)));
    kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),256), linspace(min(p(2,:)),max(p(2,:)),256));
            %kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),80), linspace(min(p(2,:)),max(p(2,:)),80));
            kare(isnan(kare))=max(u);
            %kare(isnan(kare))=40;
            imagesc(kare);colorbar;
            set(colorbar,'FontSize', 30)
            axis xy; axis tight;%axis square;axis off;
            colormap hot;
    figure;
    u=data((n_p+1):2*n_p);
    %u=u*1000;
    kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),256), linspace(min(p(2,:)),max(p(2,:)),256));
            %kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),80), linspace(min(p(2,:)),max(p(2,:)),80));
            kare(isnan(kare))=max(u);
            imagesc(kare);colorbar;
            set(colorbar,'FontSize', 20)
            axis xy; axis tight;axis square;axis off;
            colormap hot;
elseif flag==4
    %data=(data/(2.3*13*1000))*1e9;
    u=data;
    %u=1./(3*(data(1:n_p)));
    % need to set the image dimension in kare!!!
%     kare =tri2grid(p,t,u,linspace(min(p(1,:)+0.2),max(p(1,:)-0.2),141), linspace(min(p(2,:)+0.2),max(p(2,:)-0.2),141));
% kare =tri2grid(p,t,u,linspace(min(p(1,:)+0.2),max(p(1,:)-0.2),162), linspace(min(p(2,:)+0.2),max(p(2,:)-0.2),158));
    kare =tri2grid(p,t,u,linspace(min(p(1,:)+0.2),max(p(1,:)-0.2),512), linspace(min(p(2,:)+0.2),max(p(2,:)-0.2),512));
%             kare =tri2grid(p,t,u,linspace(min(p(1,:)),max(p(1,:)),80), linspace(min(p(2,:)),max(p(2,:)),80));
            %kare(isnan(kare))=10;
            kare(isnan(kare))=min(u);
            %kare(isnan(kare))=;
            %kare(isnan(kare))=min(data);
            
            imagesc(kare);colorbar;
            
            set(colorbar,'FontSize', 20)
            axis xy;% axis tight;axis square; axis off;
            colormap hot;
end
                