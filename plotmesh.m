function [mesh5]=plotmesh(mymesh,flag)
mymesh.cx=zeros(1,length(mymesh.t));
mymesh.cy=zeros(1,length(mymesh.t));
for i=1:length(mymesh.t) 
     mymesh.cx(i)=(mymesh.p(1,mymesh.t(1,i))+mymesh.p(1,mymesh.t(2,i))+mymesh.p(1,mymesh.t(3,i)))/3;
     mymesh.cy(i)=(mymesh.p(2,mymesh.t(1,i))+mymesh.p(2,mymesh.t(2,i))+mymesh.p(2,mymesh.t(3,i)))/3;
end
pdemesh(mymesh.p, mymesh.e, mymesh.t); %plot a PDE triangular mesh
axis equal; axis tight; axis xy;
if (nargin==1)
    flag = 0;
end
switch flag
        case {'nodes','n', 'N'}
        for i=1:length(mymesh.p) 
            text(mymesh.p(1,i), mymesh.p(2,i), int2str(i)); 
        end
    case {'element','e', 'E'}
        for i=1:length(mymesh.t) 
            text(mymesh.cx(i), mymesh.cy(i), int2str(i)); 
        end
    case {'region','r', 'R'}        
            for i=1:length(mymesh.t) 
                text(mymesh.cx(i), mymesh.cy(i), int2str(mymesh.t(4,i))); 
            end     
   case {'source', 's', 'S'}
        if not(isfield(mymesh, 'sourcecord'))
            disp('Source coordinates are not defined in the mesh...'); %anything that's not in source, then not defined
            return;
        end
        for i=1:size(mymesh.sourcecord,1)
            ss = text(mymesh.sourcecord(i,1), mymesh.sourcecord(i,2), int2str(i)); %adding text to the location
            set(ss, 'Color','r', 'FontSize', 30) %set the specific number to the source location
        end
    case {'detector', 'd', 'D'}
        if not(isfield(mymesh, 'detector')) & not(isfield(mymesh, 'detectorcord'))
            disp('Detectors are not defined in the mesh...'); %anything that's not a detector value, then not defined
            return;
        end
        
            for i=1:length(mymesh.detectorcord)
                dd = text(mymesh.detectorcord(i,1), mymesh.detectorcord(i,2), int2str(i));
                set(dd, 'Color','g', 'FontSize', 30)
            end
        %elseif (isfield(mymesh, 'detector'))
            %for i=1:length(mymesh.detector)
            %    dd = text(mymesh.p(1,mymesh.detector(i)), mymesh.p(2,mymesh.detector(i)), int2str(i));
            %    set(dd, 'Color','b', 'FontSize', 14)
            %end
      
end








