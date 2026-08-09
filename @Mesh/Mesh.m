classdef Mesh < handle
    %MESH Class that handles the geometric description and discretisation
	% of the domain
    
    properties
        Area			%Vector containing the area/length of each element group
        Elementgroups	%Structure containing all element groups (in turn containing the base element shapes and elements)
        Nodegroups		%Nodegroups
        Nodes			%Vector containing the coordinates for all nodes
        ipcount1D		% number of one-dimensional integration point
        zeroWeight		%flag indicating whether zero-weight integration points have been added
        IPMatTag        %Per-integration-point material tag for the "Internal" group (nelem x nip). Default all 1 (single material).
    end
    
    methods
		% functions defined in other files
        f1 = plot(obj, plotnodes, plotelems, plotnames);
        xy = getIPCoords(obj, group, elems);
        check(obj);
        [N, G, w] = getVals(obj, group, elem);
		G2 = getG2(obj, group, elem);
        [n, t] = getNormals(obj, group, elem);
        
        function obj = Mesh(inProps)
             %MESH Construct an instance of this class
            if (inProps.type == "Square")
                [obj.Nodes, obj.Elementgroups, obj.Nodegroups, obj.Area, rectangular] = obj.Square_Generator(inProps);
			end
			if (inProps.type == "Fracture")
				[obj.Nodes, obj.Elementgroups, obj.Nodegroups, obj.Area, rectangular] = obj.Fracture_Generator(inProps);
			end
			if (inProps.type == "Square_WithDisc")
				[obj.Nodes, obj.Elementgroups, obj.Nodegroups, obj.Area, rectangular] = obj.Square_Generator_WithDisc(inProps);
			end
			if (inProps.type == "Seal")
				[obj.Nodes, obj.Elementgroups, obj.Nodegroups, obj.Area, rectangular] = obj.Seal_Generator(inProps);
			end
			if (inProps.type == "Seal_TwoBody")
				[obj.Nodes, obj.Elementgroups, obj.Nodegroups, obj.Area, rectangular] = obj.Seal_TwoBody_Generator(inProps);
			end
            
            obj.zeroWeight = inProps.zeroWeight;
            obj.ipcount1D = inProps.ipcount1D;
            for g=1:length(obj.Elementgroups)
               f = str2func(obj.Elementgroups{g}.type);
               obj.Elementgroups{g}.ShapeFunc = f(obj.ipcount1D, rectangular, obj.zeroWeight);
            end
            if (obj.zeroWeight)
                obj.ipcount1D = obj.ipcount1D+2;
            end

            % Initialize material tag for the "Internal" group (default single material = 1).
            % Other models look this up to pick per-IP material parameters.
            for g = 1:length(obj.Elementgroups)
                if obj.Elementgroups{g}.name == "Internal"
                    nelem_int = size(obj.Elementgroups{g}.Elems, 1);
                    nip_int   = obj.Elementgroups{g}.ShapeFunc.ipcount;
                    obj.IPMatTag = ones(nelem_int, nip_int);
                    break;
                end
            end

            % Auto-tag by interface y-coordinate (Seal-type, two-material glyd-ring).
            if isfield(inProps, 'interfaceY') && ~isempty(inProps.interfaceY) && inProps.interfaceY > 0
                obj.tagMaterialsByY("Internal", inProps.interfaceY);
            end
            % Optional transport-control tag: PTFE barrier on the high-pressure
            % side so left-to-right transport must pass through material 2 first.
            if isfield(inProps, 'interfaceX') && ~isempty(inProps.interfaceX) && inProps.interfaceX > 0
                obj.tagMaterialsByX("Internal", inProps.interfaceX);
            end
        end

        function tagMaterialsByY(obj, groupname, interfaceY)
            % Tag integration points by y-coordinate.
            %   y <  interfaceY  -> tag 1 (lower layer, e.g. NBR storage ring)
            %   y >= interfaceY  -> tag 2 (upper layer, e.g. PTFE slipper)
            g = obj.getGroupIndex(groupname);
            nelem = size(obj.Elementgroups{g}.Elems, 1);
            nip   = obj.Elementgroups{g}.ShapeFunc.ipcount;
            tags = ones(nelem, nip);
            for e = 1:nelem
                xy = obj.getIPCoords(g, e);  % 2 x nip (row 1 = x, row 2 = y)
                for ip = 1:nip
                    if xy(2, ip) >= interfaceY
                        tags(e, ip) = 2;
                    end
                end
            end
            obj.IPMatTag = tags;
            n1 = sum(tags(:) == 1);
            n2 = sum(tags(:) == 2);
            fprintf("[Mesh] Material tagging by interfaceY=%.3f mm: %d IPs in mat1, %d IPs in mat2\n", ...
                interfaceY*1e3, n1, n2);
        end

        function tagMaterialsByX(obj, groupname, interfaceX)
            % Tag integration points by x-coordinate.
            %   x <= interfaceX -> tag 2 (pressure-side PTFE barrier)
            %   x >  interfaceX -> tag 1 (downstream NBR region)
            g = obj.getGroupIndex(groupname);
            nelem = size(obj.Elementgroups{g}.Elems, 1);
            nip   = obj.Elementgroups{g}.ShapeFunc.ipcount;
            tags = ones(nelem, nip);
            for e = 1:nelem
                xy = obj.getIPCoords(g, e);  % 2 x nip (row 1 = x, row 2 = y)
                for ip = 1:nip
                    if xy(1, ip) <= interfaceX
                        tags(e, ip) = 2;
                    end
                end
            end
            obj.IPMatTag = tags;
            n1 = sum(tags(:) == 1);
            n2 = sum(tags(:) == 2);
            fprintf("[Mesh] Material tagging by interfaceX=%.3f mm: %d IPs in mat1, %d IPs in mat2\n", ...
                interfaceX*1e3, n1, n2);
        end
        
        function groupIndex = getGroupIndex(obj, groupname)
			% returns the element group index for a string "groupname"
            groupIndex = -1;
            for i=1:length(obj.Elementgroups)
               if (groupname == obj.Elementgroups{i}.name)
                   groupIndex = i;
               end
            end
            if (groupIndex == -1)
                msg = "Elementgroup "+groupname+" is not defined.";
                error(msg);
            end
		end

		function groupIndex = getNodeGroupIndex(obj, groupname)
			% returns the node group index for a string "groupname"
            groupIndex = -1;
            for i=1:length(obj.Nodegroups)
               if (groupname == obj.Nodegroups{i}.name)
                   groupIndex = i;
               end
            end
            if (groupIndex == -1)
                msg = "Nodegroup "+groupname+" is not defined.";
                error(msg);
            end
        end
        
        function myNode = getNodes(obj, group, elem)
			%Gets the nodes corresponding to the element number elem within
			%group group
            myNode = obj.Elementgroups{group}.Elems(elem,:);
        end
        
        function nds = GetAllNodesForGroup(obj, groupindex)
			%Gets all nodes for an element group
            myElems = obj.Elementgroups{groupindex}.Elems;
            nds = unique(reshape(myElems, [], 1));
        end
        
        
    end
end
