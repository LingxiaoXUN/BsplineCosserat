function [X,Y,Z]=Getcircle_rod(Rod)

g = Rod.g_list;
n = Rod.Num_int+1;
section = Rod.Material.crossection;
if strcmp(section, 'circle')
    R = Rod.Material.R_list;
    num=15;
    alpha      =linspace(0,2*pi,num);
    X=zeros(num,n);
    Y=zeros(num,n);
    Z=zeros(num,n);
    for i = 1:n

        R_here=R(i);

        circle    = [ zeros(1,num)       ;
            0+R_here*sin(alpha)  ;
            0+R_here*cos(alpha)  ;
            ones(1,num)      ];     % (0,0) is origin of the circle

        robot  = g(:,4*i-3:4*i)*circle;  % inertial frame

        X(:,i)=robot(1,:)';
        Y(:,i)=robot(2,:)';
        Z(:,i)=robot(3,:)';

    end
elseif strcmp(section, 'rectangle')
    rectangle = Rod.Material.rectangle;
    h = rectangle(1); b = rectangle(2);
    X=zeros(5,n);
    Y=zeros(5,n);
    Z=zeros(5,n);
    for i = 1:n

        rectangle_section = [ zeros(1,5)       ;
            b/2 -b/2 -b/2 b/2  b/2;
            h/2  h/2 -h/2 -h/2 h/2;
            ones(1,5)      ];     % (0,0) is origin of the circle

        robot  = g(:,4*i-3:4*i)*rectangle_section;  % inertial frame

        X(:,i)=robot(1,:)';
        Y(:,i)=robot(2,:)';
        Z(:,i)=robot(3,:)';
    end
end

