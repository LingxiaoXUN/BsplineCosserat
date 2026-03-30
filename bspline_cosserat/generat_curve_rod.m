N = 1000;
x = linspace(0,1,N);
y = 0.15*cos(pi*(x-0.5)/0.5);
z = zeros(1,N);
a_list = zeros(6,N);
plot3(x,y,z)
axis equal
dydx = -2*pi*0.15*sin(pi*(x-0.5)/0.5);
L = 0;
l = zeros(1,N);
for i = 1:N-1
    p = [x(i+1);y(i+1);z(i+1)];
    p_ = [x(i);y(i);z(i)];
    dL = norm(p-p_);
    L = L+dL;
    l(i+1) = L;
end
s_list = zeros(1,N);
for i = 1:N
    s_list(i) = l(i)/L;
    n = [1;dydx(i);0];
    n = n/norm(n);
    theta = acos(n'*[1;0;0]);
    a_list(:,i) = [x(i);y(i);z(i);0;0;theta];
end



