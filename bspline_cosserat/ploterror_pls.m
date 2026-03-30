close all
plist1 = Scene.Objects{1}.a_list(4:6,:);
plist2 = Scene.Objects{2}.a_list(4:6,:);
ep = zeros(size(plist1,2),1);
for i = 1:size(plist1,2)
    p1 = [plist1(1,i);plist1(3,i)];
    p2 = [plist2(1,i);plist2(3,i)];
    ep(i) = norm(p1-p2);
end
plot(ep)