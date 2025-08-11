function sourcecord=findsourcecord(edge,temp,ltr)
ne=size(temp,2);
for i=1:ne
    domain=edge(temp(i),4);
    switch domain 
        case 1
            sourcecord(i,1)=edge(temp(i),2);
            sourcecord(i,2)=edge(temp(i),3)+ltr;
        case 2
            sourcecord(i,1)=edge(temp(i),2);
            sourcecord(i,2)=edge(temp(i),3)-ltr;
    end
end