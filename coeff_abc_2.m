function linear=coeff_abc_2(tt)
% t should look like (3,2)
% "3" means three points in each elment
% "2" means (x,y)
A=zeros(3,3);
x1=tt(1,1);y1=tt(1,2);
x2=tt(2,1);y2=tt(2,2);
x3=tt(3,1);y3=tt(3,2);



denominator=-x2*y1 +x3*y1 +x1*y2 -x3*y2 -x1*y3 +x2*y3;
     
A(1,1)=-x3*y2+x2*y3;
A(1,2)=x3*y1-x1*y3;
A(1,3)=-x2*y1+x1*y2;


A(2,1)=y2-y3;
A(2,2)=-y1+y3;
A(2,3)=y1-y2;


A(3,1)=-x2+x3;
A(3,2)=x1-x3;
A(3,3)=-x1+x2;

linear=A/denominator;
