classdef NurbsPreparation
    properties
        NumNodes        % node number for s
        Order
        Num_int
        NodeVector
        N
        Nds
        Ndds
        ds
        Coords
        Num_dimension
    end
    methods
        function Nurbs = NurbsPreparation(NurbsSetting)
            Nurbs.Num_int = 500;
            Nurbs.NumNodes = NurbsSetting(1);
            Nurbs.Order = NurbsSetting(2);
            Nurbs.Coords = linspace(0.00000001,0.99999999,500);
            Nurbs.ds = Nurbs.Coords(2)-Nurbs.Coords(1);
            Nurbs.NodeVector = Nurbs.U_quasi_uniform();
            Nurbs.Num_dimension = NurbsSetting(3);
            Nurbs.N = Nurbs.BF_assemble(NurbsSetting(3));
            Nurbs.Nds = Nurbs.BFdot_assemble(NurbsSetting(3));
            Nurbs.Ndds = Nurbs.BFddot_assemble(NurbsSetting(3));
        end
        function NodeVector = U_quasi_uniform(Nurbs)
            n = Nurbs.NumNodes-1;
            k = Nurbs.Order;
            % 准均匀B样条的节点向量计算，共n+1个控制顶点，k次B样条
            NodeVector = zeros(1, n+k+2);
            piecewise = n - k + 1;       % 曲线的段数
            if piecewise == 1       % 只有一段曲线时，n = k
                for i = n+2 : n+k+2
                    NodeVector(1, i) = 1;
                end
            else
                flag = 1;       % 不止一段曲线时
                while flag ~= piecewise
                    NodeVector(1, k+1+flag) = NodeVector(1, k + flag) + 1/piecewise;
                    flag = flag + 1;
                end
                NodeVector(1, n+2 : n+k+2) = 1;
            end
        end
        function Nik = BF_assemble(Nurbs,m)
            Vector = Nurbs.NodeVector;
            n = Nurbs.NumNodes-1;
            k = Nurbs.Order;

            U = Nurbs.Coords;
            Nik = zeros(length(U),(n+1));
            for j = 1 : length(U)
                u = U(j);
                for i = 0 : 1 : n
                    Nik(m*j-m+1:m*j,m*(i+1)-m+1:m*(i+1)) = BaseFunction(i, k , u, Vector)*eye(m);
                end
            end
        end
        function Nikdot = BFdot_assemble(Nurbs,m)
            Vector = Nurbs.NodeVector;
            n = Nurbs.NumNodes-1;
            k = Nurbs.Order;
            U = Nurbs.Coords;
            Nikdot = zeros(length(U),(n+1));
            for j = 1 : length(U)
                u = U(j);
                for i = 0 : 1 : n
                    Nikdot(m*j-m+1:m*j,m*(i+1)-m+1:m*(i+1)) = BFdot(i, k , u, Vector)*eye(m);
                end
            end
        end
        function Nikddot = BFddot_assemble(Nurbs,m)
            Vector = Nurbs.NodeVector;
            n = Nurbs.NumNodes-1;
            k = Nurbs.Order;
            U = Nurbs.Coords;
            Nikddot = zeros(m*length(U),m*(n+1));
            for j = 1 : length(U)
                u = U(j);
                for i = 0 : 1 : n
                    Nikddot(m*j-m+1:m*j,m*(i+1)-m+1:m*(i+1)) = BFddot(i, k , u, Vector)*eye(m);
                end
            end
        end
    end
end