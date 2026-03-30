function draw_hand()
    figure;
    hold on;
    axis equal;
    view(3);
    xlabel('X');
    ylabel('Y');
    zlabel('Z');
    
    % 手掌参数
    palm_width = 8;
    palm_height = 1;
    palm_length = 6;
    
    % 画手掌 (使用立方体模拟)
    [X,Y,Z] = meshgrid([0 palm_width], [0 palm_length], [0 palm_height]);
    fill3([0 palm_width palm_width 0], [0 0 palm_length palm_length], [0 0 0 0], [0.8 0.6 0.4]); % 底面
    fill3([0 palm_width palm_width 0], [0 0 palm_length palm_length], [palm_height palm_height palm_height palm_height], [0.8 0.6 0.4]); % 顶面

    % 手指参数
    finger_radius = 0.5;
    finger_lengths = [3 2.5 2.5]; % 每节长度
    
    finger_bases = [1 2 3.5 5 6.5]; % 手指基座在X轴的位置
    
    for i = 1:5
        base_x = finger_bases(i);
        base_y = palm_length;
        base_z = palm_height;
        draw_finger(base_x, base_y, base_z, finger_radius, finger_lengths);
    end
end

function draw_finger(base_x, base_y, base_z, r, lengths)
    theta = linspace(0, 2*pi, 20);
    [Xc, Zc] = meshgrid(cos(theta), sin(theta));
    Xc = Xc * r;
    Zc = Zc * r;
    
    segment_angle = 20; % 模拟关节弯曲

    current_pos = [base_x; base_y; base_z];
    current_angle = 0;
    
    for i = 1:length(lengths)
        h = lengths(i);
        Yc = repmat(linspace(0, h, 2), length(theta), 1);
        
        % 旋转当前段
        Ry = [cosd(current_angle) 0 sind(current_angle);
              0 1 0;
              -sind(current_angle) 0 cosd(current_angle)];
        
        coords = [Xc(:)'; Yc(:)'; Zc(:)'];
        rotated = Ry * coords;
        
        Xs = reshape(rotated(1, :), size(Xc)) + current_pos(1);
        Ys = reshape(rotated(2, :), size(Xc)) + current_pos(2);
        Zs = reshape(rotated(3, :), size(Xc)) + current_pos(3);
        
        surf(Xs, Ys, Zs, 'FaceColor', [1 0.8 0.6], 'EdgeColor', 'none');
        
        % 更新起点位置为下一个关节
        delta = Ry * [0; h; 0];
        current_pos = current_pos + delta;
        current_angle = current_angle + segment_angle; % 弯曲一下
    end
end
