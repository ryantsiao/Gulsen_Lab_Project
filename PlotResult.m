
function [vq,Image] = PlotResult(mesh,data,Resolution,ColorOption,axisOption,plotOn)

xx=mesh.p(1,:);
yy=mesh.p(2,:);

[xq,yq]=meshgrid(linspace(min(xx),max(xx),Resolution),linspace(min(yy),max(yy),Resolution));
vq=griddata(xx,yy,data,xq,yq);

if plotOn==1
    
    figure;
    if axisOption==1
    % on pixel
    Image=imshow(vq,[]);
    else 
    % on x and y
    Image=imshow(vq,[],'Xdata',linspace(min(xx),max(xx),Resolution),'YData',linspace(min(yy),max(yy),Resolution));
    end
    
set(gca,'YDir','normal');
set(Image, 'AlphaData', ~isnan(vq));
colormap(gca, ColorOption);
colorbar;
axis off

end
end

