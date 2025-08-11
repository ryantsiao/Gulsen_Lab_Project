function [temp lightinten source sourcecord]=SouceDistribution(cmesh,theta,Middle)
l_pn=length(Middle);
edge=cmesh.newe;
ltr=0.0;%0.1;
for ikk=1:l_pn
    temp{ikk}=((Middle(ikk)-theta(ikk)):(Middle(ikk)+theta(ikk)));
    sl=theta(ikk)*2+1;
    sourcecord{ikk}=findsourcecord(edge,temp{ikk},ltr);
    source{ikk}=[];
    for sind=1:sl
        [~,source{ikk}(sind),~,d]=tri2grid(cmesh.p, cmesh.t,ones(length(cmesh.p),1),sourcecord{ikk}(sind,1),sourcecord{ikk}(sind,2));
    end
    
end
cmesh.sourcecord=sourcecord;
cmesh.source=source;% index of the triangle containing the source specified by source coord
% figure;plotmesh(cmesh);
% for i=1:(length(temp))
% text(sourcecord( i,1), sourcecord( i,2),int2str(i));
% end
lightinten=[];

% n_light=length(temp{1});
% b1 =      0.4994 ;% (0.4994, 0.4994)
% c1 =      0.5434 ;% (0.5434, 0.5434)
%
% x=0:1/(n_light*2-1):1;
% y =gaussmf(x,[c1/sqrt(2) b1]);
% % figure;
% % plot(x,y);
% lightinten{1}=y((theta+2):(n_light*2-theta));
% % xlabel('gaussmf, P=[2 5]')
% if l_pn>1
for ikk=1:l_pn
    n_light=length(temp{ikk});
    if n_light==1
        lightinten{ikk}=1;
    else
        
        b1 =      0.4994 ;% (0.4994, 0.4994)
        c1 =      0.5434 ;% (0.5434, 0.5434)
        
        x=0:1/(n_light-1):1;
        y =gaussmf(x,[c1/sqrt(2) b1]);
        figure;
        plot(x,y);
        lightinten{ikk}=y;
        % xlabel('gaussmf, P=[2 5]')
    end
end
% end

cmesh.lightinten=lightinten;

