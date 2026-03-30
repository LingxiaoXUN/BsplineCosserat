classdef Geo_NURBSrod2
    properties
        Num_point % number of control points
        order %
        q % control points [position;orientation]
    end
    methods
        function NURBSrod = Geo_NURBSrod(Num_point,order,q)
            NURBSrod.Num_point = Num_point;
            NURBSrod.order = order;
            NURBSrod.q = q; % initial position
        end
        function NURBSrod = refine(NURBSrod, insert_knots)
            %to insert more knots in the NURBS
        end
        function [N, dNds] = GetBasisFunction
            NurbsPreparation(NurbsSetting);
    end
end