function [X,Y,Z]=Getcircle(g)

global gv
U=gv.X;
R=gv.R;
n = length(U);

num=20;
alpha      =linspace(0,2*pi,num);

% X=zeros(num+1,sum(num_disc));
% Y=zeros(num+1,sum(num_disc));
% Z=zeros(num+1,sum(num_disc));

X=zeros(num,n);
Y=zeros(num,n);
Z=zeros(num,n);

% k=[9 15 20 ];
    
for i = 1:n
    
    R_here=R(i);
    
%     circle    = [ zeros(1,num)       0;
%                 0+R_here*sin(alpha)  0;
%                 0+R_here*cos(alpha)  0;
%                     ones(1,num)      1];     % (0,0) is origin of the circle
                
    circle    = [ zeros(1,num)       ;
                0+R_here*sin(alpha)  ;
                0+R_here*cos(alpha)  ;
                    ones(1,num)      ];     % (0,0) is origin of the circle
    
    robot  = g(:,4*i-3:4*i)*circle;  % inertial frame
    
    X(:,i)=robot(1,:)';
    Y(:,i)=robot(2,:)';
    Z(:,i)=robot(3,:)';
    
end

