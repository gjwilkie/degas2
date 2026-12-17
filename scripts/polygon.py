import numpy as np
import copy
import sys
import matplotlib.pyplot as plt

# A polygon is an ordered set of vertices, connected by segments which close in on itself.
class Polygon:
    """
    A helper class to build polygons for definegeometry2d input. Not the most concise class it could be.

    Attributes:
        num_polygons: Global integer to keep track of the total number of polygons defined
        vertices: A list of points representing a closed polygon. Accessed through add_vertex method.
        id: Integer identification for the polygon. Usually corresponds to "stratum.
        alongwall: Boolean for whether this is an external (wall) point. Incomplete feature.
        vacuum: Boolean for whether this polygon represents a vacuum zone
        split: Flag for whether this polygon is intended to split into multiple zones
    """

    numPolygons = 0 

    def __init__(self,increment=True,id=None):
        """
        Constructor for an instance of Polygon
    
        Args:
            increment: If true (default), increments numPolygons.
            id: If specified, will set this to be the id of the polygon. Otherwise, will use numPolygons to increment. Inconsistent implementation.
        """
        self.vertices = []
        if id:
            self.id = id
        else:
            self.id = Polygon.numPolygons
        if increment:
            Polygon.numPolygons += 1
        self.alongwall = False
        self.vacuum = False
        self.split = False

    # Polygons are equal if their vertices are equal
    def __eq__(self,other):
        return self.vertices == other.vertices

    def __ne__(self,other):
        return self.vertices != other.vertices

    def add_vertex(self,vertex):
        self.vertices.append(vertex)

    def split_into_zones(self):
        self.split = True

    def clear_numPolygon():
        Polygon.numPolygons = 0

    def get_n_wallnodes(self):
        """
        Method to count the number of Vertices along Polygon where wall=True
        Returns:
            nwallnodes: number of wall nodes in this polygon
        """
        nwallnodes = 0
        for vertex in self.vertices:
            if vertex.wall:
                nwallnodes += 1
        return nwallnodes

    def get_first_wallnode(self):
        """
        Method to get the first vertex along the Polygon with the wall flag True.
        Returns:
            first: index of the first wall vertex
        """

        # Expects one contiguous set of nodes that are designated as wall nodes
        # Also expects at least one node that is not a wall node.
        first = -1
        count = 0
        nvertex = len(self.vertices)
        wallarray = [0]*nvertex 
        idx = 0
        for idx in range(0,nvertex):
            if self.vertices[idx].wall:
                count += 1
                if not self.vertices[idx-1].wall:
                    first = idx
        if first == -1 and (count < len(self.vertices)):
            sys.exit("Error: get_first_wallnode could not find the first wall node.")
        return first

    def reorder_wallnodes_first(self):
        """
        Method that reorders the nodes in the polygon so that those adjacent to the wall are listed first. Usually used for triangles.

        Returns:
            nwallnodes: integer for the number of wall nodes in this polygon
        """

        nwallnodes = self.get_n_wallnodes()
        nvertex = len(self.vertices)
        if nwallnodes >= 1:
            first = self.get_first_wallnode()
            temp = copy.deepcopy(self.vertices)
            for idx in range(0,nvertex):
                temp[idx] = self.vertices[(idx+first)%nvertex]
            self.vertices = copy.deepcopy(temp)

        # use return value if expecting more than one wall segment
        return nwallnodes 

    def get_next_vertex_extrapolated_to_wall(self,wall):
        """
        Used for niche cases.
        Linearly extrapolate the last two vertices defined for this polygon
        and find the point on the specified surface which is closest to said line.
        Returns index of said point
        Method that reorders the nodes in the polygon so that those adjacent to the wall are listed first. Usually used for triangles.

        Returns:
            closest_idx: index of the wall vertex 
        """


        # These last two points defined thus far for the polygon define
        # the line to which we are seeking the closest point on wall
        point1 = self.vertices[-2].coords
        point2 = self.vertices[-1].coords

        dir = [np.sign(point2[0]-point1[0]),np.sign(point2[1]-point1[1])]

        first = True
        idx = 0
        closest_idx = 0
        for vertex in wall.vertices:
            # Only check points that are on the correct half-plane according to 
            # the directionality of the last two points
            if ( (dir[0]*(vertex.coords[0] - point1[0])>0) or (dir[0] == 0)) and \
               ( (dir[1]*(vertex.coords[1] - point1[1])>0) or (dir[1] == 0)):
                current_distance_sq = ( (point2[1]-point1[1])*(point1[0]-vertex.coords[0] )
                    - (point2[0]-point1[0])*(point1[1]-vertex.coords[1] ) )**2 \
                    / ( (point2[1]-point1[1])**2 + (point2[0]-point1[0])**2 )
                    
                if first:
                    closest_vertex=vertex
                    closest_idx = idx
                    closest_distance_sq = current_distance_sq
                    first = False
                elif current_distance_sq < closest_distance_sq:
                        closest_vertex = vertex
                        closest_idx = idx
                        closest_distance_sq = current_distance_sq
            idx +=1

        return closest_idx

    # Adds surfaces to construct a polygon. Entire is an array to determine which surfaces
    # get added in their entirity. 
    # If entire[i] = True, the entire surface[i] gets added (e.g. an open or closed flux surface)
    # If entire[i] = False, only a subset that gets added. Which points to add are determined by 
    #                extrapolating from the previous and next entire surface
#    def construct_from_surfaces(self,surfaces,entire):
#        if (len(surfaces) == 2) and surfaces[0].closed and surfaces[1].closed:
#            # To deal with two closed surfaces, connect the first points of each to form polygon
#        else:
#            reverse = False
#            for isurf in range(0,len(surfaces)):
#                if entire[isurf]:
#                    for vertex in surfaces[isurf].vertices:
#                        self.add_vertex(vertex)
#                    # Reverse direction for next entire surface
#                    reverse = not reverse 
#                else:
#                    if isurf == 0:
#                        print("Error. Need to start with an entire surface in call to construct_from_surfaces. Don't know how to begin defining polygon.")
#                        sys.exit(1)
#                    idx = self.add_next_vertex_extrapolated_to_wall(surfaces[isurf])

    # wallnodes is a collection of integer identifiers that make up the outer wall
    # they must go *counter*-clockwise, start with the innermost, share a common wall (wallid)

    def close_in_universal_cell(f,wallnodes,stratum,material='C',recyc=0.98,walltemp=300.0,exitzone=True,debug=False,clockwise=False):
        """
        A widely used method to envelop the plasma/vacuum domain within the universal cell; otherwise closed by a solid surface with specified properties

        Args:
            f: opened dg2d.in file ready to write the zone/polygons necessary to close in the universal cell.
            wallnodes: list of Vertices that enclose the plasma zones.
            stratum: integer or string; first unused stratum to write
        Kwargs:
            material: (optional) string for the wall material to use
            recyc: (optional) recycling coefficient for the wall
            walltemp: (optional) float for the wall temperature in Kelvin
            exitzone: (optional) Whether to make the polygon that connects to the universal cell an exit-zone.
            debug: (optional) If true, intends for definegeometry2d to write out the polygon for debugging instead of generating the geometry.
            clockwise: (optional) If true, wallnodes are specified in clockwise order.
        """
        zone_type = "exit" if exitzone else "solid"

        f.write(f"new_zone {zone_type}\n")
        f.write("new_polygon\n")
        if not exitzone:
            f.write("  material "+material+"\n")
            f.write("  recyc_coef "+str(recyc)+"\n")
            f.write("  temperature "+str(walltemp)+"\n")
        f.write("  stratum "+str(stratum)+"\n")
        if clockwise:
            f.write(f"  wall {wallnodes[1].wall_id} {wallnodes[1].id} {wallnodes[1].id}\n")
            f.write(f"  wall {wallnodes[0].wall_id} {wallnodes[0].id} {wallnodes[0].id}\n")
        else:
            f.write(f"  wall {wallnodes[0].wall_id} {wallnodes[0].id} {wallnodes[0].id}\n")
            f.write(f"  wall {wallnodes[1].wall_id} {wallnodes[1].id} {wallnodes[1].id}\n")
        f.write("  outer 0 1\n")
        if debug:
            f.write("  print_polygon poly.out1.dat\n")
            f.write("  clear_polygon\n")
        else:
            f.write("  triangulate_polygon\n")
        f.write("\n")
        #f.write("new_zone solid\n")
        f.write("new_polygon\n")
        if not exitzone:
            f.write("  material "+material+"\n")
            f.write("  recyc_coef "+str(recyc)+"\n")
            f.write("  temperature "+str(walltemp)+"\n")
        f.write("  stratum "+str(stratum+1)+"\n")
        written_ids = []
        if clockwise:
            f.write(f"  wall {wallnodes[0].wall_id} {wallnodes[0].id} {wallnodes[0].id}\n")
            written_ids.append(wallnodes[0].id)

            for node in wallnodes[-1:0:-1]:
                if not node.id in written_ids:
                    f.write(f"  wall {node.wall_id} {node.id} {node.id}\n")
                    written_ids.append(node.id)
        else:
            for node in wallnodes[1:]:
                if not node.id in written_ids:
                    f.write(f"  wall {node.wall_id} {node.id} {node.id}\n")
                    written_ids.append(node.id)
            f.write(f"  wall {wallnodes[0].wall_id} {wallnodes[0].id} {wallnodes[0].id}\n")
        f.write("  outer 1 2 3 4\n")
        if debug:
            f.write("  print_polygon poly.out2.dat\n")
            f.write("  clear_polygon\n")
        else:
            f.write("  triangulate_polygon\n")
        f.write("\n")

    # Writes the polygon to file f
    # If debug, include lines that output polygons to poly.X.dat files
    def write_plasma_polygon_dg2d(self,f,stratum=None,wallid=None,commonzone=False,minarea=-1.0,debug=False,newzone=True):
        """
        Writes a plasma Polygon to the dg2d.in file

        Args:
            f: opened dg2d.in file ready to write the plasma polygon
            stratum: (optional) Integer stratum to label this polygon. If not specified, uses the polygon's id plus one.
            wallid: (optional) Integer id of the wall label in wallfile. Usually 1 or the polygon id. If not specified, uses the polygon id.
            commonzone: (optional) Boolean flag. If true, entire polygon is a common zone. Otherwise, instructs definegeometry2d to break up polygons into triangles, with each a unique zone. Default False.
            minarea: (optional) Float for the minimum triangle area to pass to definegeometry2d. Does not appear to work. 
            newzone: (optional) Boolean flag. If false, dose not create a new zone but appends polygon to the existing zone. Default True.
            debug: (optional) Boolean flag for whether to instruct definegeometry2d to print out polygon instead of generating geometry for this zone. Default False.
        """
        if not wallid:
            wallnum = self.id+1 
        if not stratum:
            stratum = self.id+1

        if newzone:
            f.write("new_zone plasma\n")
        f.write("new_polygon\n")
        f.write("  stratum "+str(stratum)+"\n")
        # For each point write:
        #   wall {i_wall}, {j_start}, {j_end}
        # Takes points from the i'th wall in the wallfile and adds them to this polygon.
        # With j_start=j_end, a single point is added.
        for vertex in self.vertices:
            if not vertex.wall_id:
                f.write("  wall "+str(wallid)+" "+str(vertex.id)+" "+str(vertex.id)+"\n")
            else:
                f.write("  wall "+str(vertex.wall_id)+" "+str(vertex.id)+" "+str(vertex.id)+"\n")

        if debug:
            f.write("  print_polygon poly."+str(self.id)+".dat\n")
            f.write("  clear_polygon\n")
        elif commonzone:
            # triangulate_polygon is only recommended for solid zones.
            f.write("  triangulate_polygon\n")
        else: 
            f.write("  triangulate_to_zones\n")
        if minarea > 0.0:
            print(f"Setting minarea={minarea:.1e}")
            f.write("  triangle_area "+str(minarea)+"\n")

        f.write("\n")

    def plotpolygon(self,hold=False):
        import matplotlib.pyplot as plt
        R = []
        Z = []
        for vertex in self.vertices:
            R.append(vertex.coords[0])
            Z.append(vertex.coords[1])

        #plt.clf()
        plt.plot(R,Z,"+-")
        #plt.show()

    def plot_polygons(polys):
        import matplotlib.pyplot as plt

        plt.clf()
        for poly in polys:
            R = []
            Z = []
            for vertex in poly.vertices:
                R.append(vertex.coords[0])
                Z.append(vertex.coords[1])
            plt.plot(R,Z,"+-")
        plt.show()

    def add_wall_segment(self,wall,begin_idx,end_idx,backward=False):
        if backward:
            begin=begin_idx
            end=end_idx-1
            step=-1
        else:
            begin=begin_idx
            end=end_idx+1
            step=1
        for vertex in wall.vertices[begin:end:step]:
            self.add_vertex(vertex)
 
    def add_whole_surface(self,surf,backward=False):
        if backward:
            begin=-1
            end=None
            step=-1
        else:
            begin=0
            end=None
            step=1
        for vertex in surf.vertices[begin:end:step]:
            self.add_vertex(vertex)

    def is_clockwise(self,force=False):
        Nvertex = len(self.vertices)
        sumarea = 0.0
        result = True
        for i in range(0,Nvertex):
            r1 = self.vertices[i].coords[0]
            z1 = self.vertices[i].coords[1]
            r2 = self.vertices[np.mod(i+1,Nvertex)].coords[0]
            z2 = self.vertices[np.mod(i+1,Nvertex)].coords[1]
            sumarea += (r2-r1)*(z1+z2)

        if sumarea < 0.0:
            result = False
            if force:
                newpoly = Polygon(increment=False,id=self.id)
                for i in range(0,Nvertex):
                    newpoly.add_vertex(self.vertices[Nvertex-i-1])
                self.vertices = newpoly.vertices

        return result

    def get_first_idx(self):
        # Start with vertex closest to origin
        startidx = -1
        Nvertex = len(self.vertices)
        dist = 9.0e30
        for i in range(0,Nvertex):
            if np.linalg.norm(self.vertices[i].coords) < dist:
                dist = np.linalg.norm(self.vertices[i].coords)
                startidx = i
        return startidx

    def pad_with_aux_polys(self, target_thickness=0.005, return_numpy=False, new_wall_from_aux=False):
        """ 
        Pads this Polygon instance with 'auxiliary' wall polygons.
        Strictly preserves memory mapping between the inner vertices of this Polygon 
        and the newly generated outer vertices.

        Args:
            target_thickness: (optional) float for the thickness in meters. Defaults to 5mm.
            return_numpy: (optional) bool, if True returns raw numpy arrays (P, P_inflated, quads) 
                          instead of instantiated Vertex/Polygon objects.
        Returns:
            If return_numpy=False:
                aux_polys: list of auxiliary Polygons representing independent wall behavior.
                newoutpoly: Polygon representing the outer points of the auxiliary polygons.
                newvertices: Vertices added to create auxiliary wall polygons.
            If return_numpy=True:
                P, P_inflated, quads (as raw numpy arrays)
        """
        def polygon_area(points):
            """Calculate the signed area of a polygon to determine orientation."""
            x, y = points[:, 0], points[:, 1]
            return 0.5 * np.sum(x * np.roll(y, -1) - y * np.roll(x, -1))

        # Assemble np.array of this Polygon's verts
        original_points = np.array([v.coords for v in self.vertices]) # (N_vert, 2)
        N_og_verts = len(original_points)

        # 1. Handle closed loops
        is_closed = False
        if np.allclose(original_points[0], original_points[-1]):
            is_closed = True
            P = original_points[:-1].copy()
        else:
            P = original_points.copy()
            
        # 2. Ensure strictly CCW orientation for outward normal math
        was_reversed = False
        if polygon_area(P) < 0:
            was_reversed = True
            P = P[::-1]
            
        N = len(P)
        
        # 3. Compute edge vectors and lengths
        P_next = np.roll(P, -1, axis=0)
        E = P_next - P
        L = np.linalg.norm(E, axis=1)
        
        valid_L = np.where(L == 0, 1e-8, L)
        E_dir = E / valid_L[:, None]
        
        # 4. Outward edge normals
        N_edge = np.column_stack((E_dir[:, 1], -E_dir[:, 0]))
        
        # 5. Compute vertex normals
        N_prev = np.roll(N_edge, 1, axis=0)
        N_curr = N_edge
        V_norm = N_prev + N_curr
        V_len = np.linalg.norm(V_norm, axis=1)
        
        valid_V = V_len > 1e-8
        V_norm[valid_V] = V_norm[valid_V] / V_len[valid_V, None]
        V_norm[~valid_V] = E_dir[~valid_V]
        
        # 6. Determine geometry scaling
        cos_theta = np.sum(V_norm * N_curr, axis=1)
        cos_theta = np.clip(cos_theta, 0.1, 1.0) 
        
        D = np.full(N, target_thickness, dtype=float)
        
        # 7. Local Self-Intersection Prevention (Swallowtail elimination)
        E_prev_dir = np.roll(E_dir, 1, axis=0)
        cross_prod = E_prev_dir[:, 0] * E_dir[:, 1] - E_prev_dir[:, 1] * E_dir[:, 0]
        
        is_concave = cross_prod < -1e-6
        if np.any(is_concave):
            L_prev = np.roll(L, 1)
            sin_theta = np.sqrt(1 - cos_theta**2)
            
            valid_sin = sin_theta > 1e-8
            cot_theta = np.zeros_like(cos_theta)
            cot_theta[valid_sin] = cos_theta[valid_sin] / sin_theta[valid_sin]
            cot_theta[~valid_sin] = 1e6 # Infinite safe distance
            
            safe_D = 0.5 * np.minimum(L_prev, L) * cot_theta
            D[is_concave] = np.minimum(D[is_concave], safe_D[is_concave])

        # 8. Apply the calculated offsets
        offset_lengths = D / cos_theta
        P_inflated = P + V_norm * offset_lengths[:, None]
        
        # 9. Restore original input orientation and length mappings
        if was_reversed:
            P = P[::-1]
            P_inflated = P_inflated[::-1]
            
        if is_closed:
            P = np.vstack((P, P[0]))
            P_inflated = np.vstack((P_inflated, P_inflated[0]))

        num_edges = N_og_verts - 1 if is_closed else N_og_verts

        # --- Numpy Output Early Exit ---
        if return_numpy:
            quads = []
            for i in range(num_edges):
                next_i = (i + 1) % N_og_verts
                quad = np.array([
                    P[i], 
                    P[next_i], 
                    P_inflated[next_i], 
                    P_inflated[i]
                ])
                quads.append(quad)
            return P, P_inflated, quads

        # --- API Object Construction ---
        
        # Dynamically determine the next available ID for the new Vertices
        # We try to read a `.id` attribute; if it fails, we fall back to index-based counting.
        if new_wall_from_aux:
            firstid = 0
            wall_id = max([v.wall_id for v in self.vertices if v.wall_id is not None]) + 1
            increment = True
        else:
            try:
                firstid = max(v.id for v in self.vertices) + 1
            except (AttributeError, ValueError):
                firstid = len(self.vertices) + 1
            wall_id = max([v.wall_id for v in self.vertices if v.wall_id is not None])
            increment = False

        # 10. Generate the Vertex objects for the outer boundary ONLY
        newvertices = []
        for i in range(N_og_verts):
            newvertices.append(Vertex(firstid + i, P_inflated[i, 0], P_inflated[i, 1], wall_id=wall_id))

        # 11. Build the new outer Polygon
        newoutpoly = Polygon(increment=increment)
        for v in newvertices:
            newoutpoly.add_vertex(v)

        # 12. Build the aux_polys using EXISTING inner vertices and NEW outer vertices
        aux_polys = []
        
        for i in range(num_edges):
            next_i = (i + 1) % N_og_verts
            newpoly = Polygon()
            
            # Maintain exact CW/CCW ordering parity with the original function
            if self.is_clockwise():
                newpoly.add_vertex(self.vertices[next_i])
                newpoly.add_vertex(self.vertices[i])
                newpoly.add_vertex(newvertices[i])
                newpoly.add_vertex(newvertices[next_i])
            else:
                newpoly.add_vertex(self.vertices[i])
                newpoly.add_vertex(self.vertices[next_i])
                newpoly.add_vertex(newvertices[next_i])
                newpoly.add_vertex(newvertices[i])
                
            aux_polys.append(newpoly)
            
        return aux_polys, newoutpoly, newvertices
            
    def build_aux_wall_polygons(self,firstid,thickness=0.005):
        """
        Uses a wall-defining polygon to build many individual zones adjacent to the segments that make up the limiter. 
        Allows more flexibility in defining the behavior of each individual segment. 
        Use with caution when limiter features are sub-10mm scale.
        
        Args:
            firstid: integer for the first id start building sequentially new vertices.
            thickness: (optional) float for the thickness of each auxiliary polygon in meters. Defaults to 5mm, but not universally consistent for small features.
        Returns:
            aux_polys: list of auxiliary Polygons representing independent wall behavior.
            outpoly: Polygon representing the outer points of the auxiliary polygons
            newvertices: Vertices added to create auxiliary wall polygons. To be appended to dg2d wallfile.
        """
    
        aux_polys = []
        newvertices = []
        outpoly = Polygon()

        Nvertex = len(self.vertices)

#        startidx = self.get_first_idx()
#        startidx = 0

#        v1 = self.vertices[startidx]
#        if self.is_clockwise():
#            v0 = self.vertices[np.mod(startidx-1,Nvertex)]
#            v2 = self.vertices[np.mod(startidx+1,Nvertex)]
#        else:
#            v2 = self.vertices[np.mod(startidx-1,Nvertex)]
#            v0 = self.vertices[np.mod(startidx+1,Nvertex)]
#
#        diff1 = np.array(v0.coords) - np.array(v1.coords)
#        diff2 = np.array(v2.coords) - np.array(v1.coords)
#
#        diff1 = diff1/np.linalg.norm(diff1)
#        diff2 = diff2/np.linalg.norm(diff2)
#
#        diff3 = diff1 + diff2
#        if np.linalg.norm(diff3) < 1.0e-3:
#            d1_3d = np.array([diff1[0],diff1[1],0.0])
#            phiunit = np.array([0.0,0.0,1.0])
#            diff3 = np.cross(d1_3d,phiunit)[0:2]
#        else:
#            diff3 = -diff3/np.linalg.norm(diff3)
#
        if not self.is_clockwise():
            thickness = -thickness 
#
##        alpha = np.arctan2(diff2[1],diff2[0]) - 0.5*np.arccos( np.dot(diff1,diff2)/(np.linalg.norm(diff1)*np.linalg.norm(diff2))) - np.pi
##        alpha = np.arccos(diff3
#
##        newvertices.append(Vertex(firstid,v1.coords[0]+thickness*np.cos(alpha),v1.coords[1]+thickness*np.sin(alpha)))
#        newvertices.append(Vertex(firstid,v1.coords[0]+thickness*diff3[0],v1.coords[1]+thickness*diff3[1]))
#        outpoly.add_vertex(newvertices[-1])
            
        # Go around plasma polygon and accumulate new vertices 
        # offset outward by thickness. "Outward" is defined in a vector sense:
        # find the bisecting vector between adjacent segments and negate it.
        for i in range(0,Nvertex):

            # v0, v1, and v2 are in order around the wall polygon.
            # Parity is accounted for by the sign on thickness.
            v1 = self.vertices[i]
            if self.is_clockwise():
                v0 = self.vertices[np.mod(i-1,Nvertex)]
                v2 = self.vertices[np.mod(i+1,Nvertex)]
            else:
                v2 = self.vertices[np.mod(i-1,Nvertex)]
                v0 = self.vertices[np.mod(i+1,Nvertex)]

            # diff1 and diff2 are unit vectors pointing away form v1
            diff1 = np.array(v0.coords) - np.array(v1.coords)
            diff2 = np.array(v2.coords) - np.array(v1.coords)
            diff1 = diff1/np.linalg.norm(diff1)
            diff2 = diff2/np.linalg.norm(diff2)

            # Sum of two unit vectors bisects the angle between them
            bisect = diff1 + diff2

            # Now, determine if the bisection points "inward" or "outward"
            # For clockwise (default), "inward" is "to the right" of diff2.
            convex = np.sign(np.cross(diff1,diff2))
            

            if np.linalg.norm(bisect) < 1.0e-6:
                # For colinear or nearly colinear points,
                # the outward unit vector is the cross product between diff1
                # and phi=(r cross z). 
#                d1_3d = np.array([diff1[0],diff1[1],0.0])
#                phiunit = np.array([0.0,0.0,1.0])
#                outward = convex*np.cross(d1_3d,phiunit)[0:2]
                outward = [diff1[1],-diff1[0]]
            else:
                # Otherwise, outward is the negation of the bisecting vector.
                outward = -convex*bisect/np.linalg.norm(bisect)

#            print("v1 = ",v1.coords)
#            print("  v0 = ",v0.coords)
#            print("  v2 = ",v2.coords)
#            print("  diff1 = ",diff1)
#            print("  diff2 = ",diff2)
#            print("    outward = ",outward)
   
#            alpha = np.arctan2(diff2[1],diff2[0]) - 0.5*np.arccos( np.dot(diff1,diff2)/(np.linalg.norm(diff1)*np.linalg.norm(diff2))) - np.pi
    
#            newvertices.append(Vertex(firstid+i,v1.coords[0]+thickness*np.cos(alpha),v1.coords[1]+thickness*np.sin(alpha)))
            newvertices.append(Vertex(firstid+i,v1.coords[0]+thickness*outward[0],v1.coords[1]+thickness*outward[1]))
            outpoly.add_vertex(newvertices[-1])
            #print(newvertices[-1].coords)

        # Reorder outpoly so that it starts with the appropriate segment
        
        lmin = 9e30
        idxmin=-1
        for i in range(0,Nvertex):
            rmid = 0.5* (outpoly.vertices[i].coords[0] + outpoly.vertices[np.mod(i+1,Nvertex)].coords[0])
            zmid = 0.5* (outpoly.vertices[i].coords[1] + outpoly.vertices[np.mod(i+1,Nvertex)].coords[1])
            length= np.sqrt(rmid**2+zmid**2)
            if length < lmin:
                lmin = length
                idxmin = i

        newoutpoly = Polygon(increment=False)
        for i in range(0,Nvertex):
            newoutpoly.add_vertex( outpoly.vertices[np.mod(idxmin+i,Nvertex)] )
 
        # Build new polygons
        for i in range(0,Nvertex):
            newpoly = Polygon()
            if self.is_clockwise():
                newpoly.add_vertex(self.vertices[np.mod(i+1,Nvertex)])
                newpoly.add_vertex(self.vertices[i])
                newpoly.add_vertex(newvertices[i])
                newpoly.add_vertex(newvertices[np.mod(i+1,Nvertex)])
            else:
                newpoly.add_vertex(self.vertices[i])
                newpoly.add_vertex(self.vertices[np.mod(i+1,Nvertex)])
                newpoly.add_vertex(newvertices[np.mod(i+1,Nvertex)])
                newpoly.add_vertex(newvertices[i])
            aux_polys.append(newpoly)

        return aux_polys, newoutpoly, newvertices

# A surface is also an ordered set of vertices, but can be open or closed
# The vertices that make up various surfaces are combined to make a polygon
class Surface:
    numSurfaces = 0
    def __init__(self,id_in):
        self.vertices = []
        Surface.numSurfaces +=1
        self.id = Surface.numSurfaces
        self.closed = True

    def make_open(self):
        self.closed = False
    def make_closed(self):
        self.closed = True

    # Find the N vertices on surface that are closest to given vertex
    def get_N_closest_vertices(self,N,vertex_in):
        surf_use = copy.deepcopy(self)
        closest_idxs = []
        for i in range(0,N):
            first = True
            for iv in range(0,len(self.vertices)):
                distance_sq = (surf_use.vertices[iv].coords[0]-vertex_in.coords[0])**2 + \
                        (surf_use.vertices[iv].coords[1]-vertex_in.coords[1])**2 
                if first:
                    first=False
                    closest_distance_sq= distance_sq
                    closest_vertex_idx = iv
                    closest_vertex = self.vertices[iv]
                elif distance_sq < closest_distance_sq:
                    closest_distance_sq= distance_sq
                    closest_vertex_idx = iv
                    closest_vertex = self.vertices[iv]
            closest_idxs.append(closest_vertex_idx)
            surf_use.vertices[closest_vertex_idx].coords = [np.nan]*2
        return closest_idxs


    def add_vertex(self,vertex):
        self.vertices.append(vertex)

    # Take the given index, and add it the surface at the appropriate point
    # (as determined by the two closest vertices on the surface)
    def insert_vertex_into_surface(self,vertex_in):
        closest_idxs = self.get_N_closest_vertices(2,vertex_in)

        if not abs(closest_idxs[1] - closest_idxs[0]) == 1:
            print("Error: could not find two adjacent indices in which to insert new point.")
            sys.exit(1)

        self.vertices.insert(max(closest_idxs),vertex_in)

        return max(closest_idxs)

    def clear_numSurface():
        Surface.numSurfaces=0

    # Return two polygons defined by two closed surfaces.
    def genpolys_from_two_closed_surfs(inner,outer):
        poly1 = Polygon(increment=False)
        poly1.add_vertex(outer.vertices[0])
        poly1.add_vertex(outer.vertices[1])
        poly1.add_vertex(inner.vertices[1])
        poly1.add_vertex(inner.vertices[0])
        poly1.add_vertex(outer.vertices[0])

        poly2 = Polygon(increment=False)
        for vertex in inner.vertices[1:]:
            poly2.add_vertex(vertex)
        poly2.add_vertex(inner.vertices[0])
        poly2.add_vertex(outer.vertices[0])
        for vertex in outer.vertices[-1:0:-1]:
            poly2.add_vertex(vertex)
        poly2.add_vertex(inner.vertices[1])

        return poly1, poly2
            
    # Here we wish to include the whole surface and the wall between where it intersects
    def genpoly_from_rightwall_and_surface(wall,surface):

        poly = Polygon(increment=False)
        poly.add_whole_surface(surface,backward=True)

        wallidx_intersect_upper = poly.get_next_vertex_extrapolated_to_wall(wall)
        dummy = Polygon(increment=False)
        dummy.add_whole_surface(surface)
        wallidx_intersect_lower = dummy.get_next_vertex_extrapolated_to_wall(wall)

        poly.add_wall_segment(wall,wallidx_intersect_upper,wallidx_intersect_lower,backward=True)
        
        poly.add_vertex(surface.vertices[-1])

        return poly
    
    def genpoly_from_two_open_surfs(inner,outer,wall):

        poly = Polygon(increment=False)
        poly.add_whole_surface(outer)

        wallidx_intersect_br = poly.get_next_vertex_extrapolated_to_wall(wall)
        dummy = Polygon(increment=False)
        dummy.add_whole_surface(inner)
        wallidx_intersect_bl = dummy.get_next_vertex_extrapolated_to_wall(wall)

        poly.add_wall_segment(wall,wallidx_intersect_br,wallidx_intersect_bl,backward=True)

        poly.add_whole_surface(inner,backward=True)
        wallidx_intersect_ul = poly.get_next_vertex_extrapolated_to_wall(wall)
        dummy = Polygon(increment=False)
        dummy.add_whole_surface(outer,backward=True)
        wallidx_intersect_ur = dummy.get_next_vertex_extrapolated_to_wall(wall)

        poly.add_wall_segment(wall,wallidx_intersect_ul,wallidx_intersect_ur,backward=True)
       
        poly.add_vertex(outer.vertices[0])

        return poly



    # Creates the outer polygon from the solid wall Surface, writes it to file f
    # If debug, include lines that output polygons to poly.X.dat files
    def write_solid_polygon_dg2d(self,stratum,f,material,recyc,walltemp=300.0,debug=False,clockwise=False):
        f.write("new_zone solid\n")
        f.write("new_polygon\n")
        f.write("  stratum "+str(stratum)+"\n")
        f.write("  material "+material+"\n")
        f.write("  recyc_coef "+str(recyc)+"\n")
        f.write("  temperature "+str(walltemp)+"\n")
        f.write("  wall "+str(self.id)+" 0 1 \n ")
        f.write("  outer 1 0 \n")
        #f.write("  outer 0 1 \n")
        f.write("  wall "+str(self.id)+" 0 0 \n ")
        if debug:
            f.write("  print_polygon poly."+str(stratum)+".dat\n")
            f.write("  clear_polygon\n")
        else:
            f.write("  triangulate_polygon\n")
        f.write("\n")
 
        f.write("new_zone solid\n")
        f.write("new_polygon\n")
        f.write("  stratum "+str(stratum+1)+"\n")
        f.write("  material "+material+"\n")
        f.write("  recyc_coef "+str(recyc)+"\n")
        f.write("  temperature "+str(walltemp)+"\n")
        f.write("  wall "+str(self.id)+" 1 * \n ")
        f.write("  wall "+str(self.id)+" 0 0 \n ")
        f.write("  outer 1 2 3 4\n")
        f.write("  wall "+str(self.id)+" 1 1 \n ")
        if debug:
            f.write("  print_polygon poly."+str(stratum+1)+".dat\n")
            f.write("  clear_polygon\n")
        else:
            f.write("  triangulate_polygon\n")
        f.write("\n")

    def write_solid_polygon_with_exit(self,stratum,f,exitnodes,material,recyc,walltemp=300.0,debug=False):
        f.write("new_zone exit\n")
        f.write("new_polygon\n")
        f.write("  stratum "+str(stratum)+"\n")
        f.write("  wall "+str(self.id)+" "+str(exitnodes[0])+" "+str(exitnodes[1])+"\n")
        f.write("  outer 2 3 \n")
        if debug:
            f.write("  print_polygon poly."+str(stratum)+".dat\n")
            f.write("  clear_polygon\n")
        else:
            f.write("  triangulate_polygon\n")
        f.write("\n")
 
        f.write("new_zone solid\n")
        f.write("new_polygon\n")
        f.write("  stratum "+str(stratum+1)+"\n")
        f.write("  material "+material+"\n")
        f.write("  recyc_coef "+str(recyc)+"\n")
        f.write("  temperature "+str(walltemp)+"\n")
        f.write("  wall "+str(self.id)+" "+str(exitnodes[1])+" * \n")
        f.write("  wall "+str(self.id)+" 0 "+str(exitnodes[0])+"\n ")
        f.write("  outer 3\n")
        f.write("  outer 0 1 2\n")
        if debug:
            f.write("  print_polygon poly."+str(stratum+1)+".dat\n")
            f.write("  clear_polygon\n")
        else:
            f.write("  triangulate_polygon\n")
        f.write("\n")
        
    def plot_surfaces(surfs):
        for surf in surfs:
            R = []
            Z = []
            for vertex in surf.vertices:
                R.append(vertex.coords[0])
                Z.append(vertex.coords[1])
            plt.plot(R,Z,"+-")
            plt.plot(R[0],Z[0],"o")
        plt.show()

class Vertex:
    """
    A helper class to build polygons for definegeometry2d.

    Attributes:
        coords: 2-element array representing R,Z coordinates for the vertex.
        id: Integer identification number for the vertex. Must be passed to constructor.
        wall: Boolean flag for whether this vertex is "outer"; along the wall.
        wall_id: Id for the vertex in the context of the "wallfile". Inconsistent implementation?
    """
    def __init__(self,id_in,R,Z, wall=False, wall_id=None):
        """
        Constructor for Vertex class instance.

        Args:
            id_in: Mandatory integer identifier.
            R: Float R coordinate
            Z: Float Z coordinate
        """

        self.coords = [R,Z]
        self.id = id_in 
        self.wall = wall
        self.wall_id = wall_id

    # Nodes are the same the coordinates are equal
    def __eq__(self,other):
        if not isinstance(other,Vertex):
            return NotImplemented
        return (self.coords[0] == other.coords[0]) and (self.coords[1] == other.coords[1])

    def __ne__(self,other):
        if not isinstance(other,Vertex):
            return NotImplemented
        return not ( (self.coords[0] == other.coords[0]) and (self.coords[1] == other.coords[1]) )

def infer_wall_nodes(internal_triangles, external_triangles):
    wallnodes = []

    for tri_ext in external_triangles:
        for ext_node in tri_ext.vertices:
                for tri_int in internal_triangles:
                    if ext_node in tri_int.vertices and not ext_node in wallnodes:
                        wallnodes.append(ext_node)
                        wallnodes[-1].id = ext_node.id
                        ext_node.wall = True

#    # Remove duplicates
#    new_wallnodes = []
#    new_wallnodes.append(wallnodes[0])
#    for node in wallnodes:
#        duplicate = False
#        for newnode in new_wallnodes:
#            if node.id != newnode.id:
#                duplicate = True
#        if not duplicate:
#            new_wallnodes.append(node)
#            new_wallnodes[-1].id = node.id
#
#    return new_wallnodes
    return wallnodes

# x_corners and z_corners are 2D arrays of the same shape
def get_polys_from_corners(x_corners,z_corners):
    Nx=len(x_corners[:,0])
    Nz=len(x_corners[0,:])
    nodes = []
    for ix in range(0,Nx):
        for iz in range(0,Nz):
            nodes.append(Vertex(ix*Nz+iz,x_corners[ix,iz],z_corners[ix,iz]))
            if (ix == 0) or (ix == Nx) or (iz == 0) or (iz == Nz):
                nodes[-1].wall = True

    polys=[]
    centers = np.zeros(((Nx-1)*(Nz-1),2))
    for ix in range(0,Nx-1):
        for iz in range(0,Nz-1):
            poly=Polygon()
            if nodes[ix*Nz+iz].id != ix*Nz+iz:
                exit("Node index not what was expected")
            poly.add_vertex(nodes[ix*Nz+iz])
            poly.add_vertex(nodes[ix*Nz+iz+1])
            poly.add_vertex(nodes[(ix+1)*Nz+iz+1])
            poly.add_vertex(nodes[(ix+1)*Nz+iz])
            polys.append(poly)
            centers[ix*(Nz-1)+iz,0] = 0.25*(x_corners[ix,iz]+x_corners[ix+1,iz]+x_corners[ix+1,iz+1]+x_corners[ix,iz+1])
            centers[ix*(Nz-1)+iz,1] = 0.25*(z_corners[ix,iz]+z_corners[ix+1,iz]+z_corners[ix+1,iz+1]+z_corners[ix,iz+1])
    
    return nodes,polys, centers


def purge_invalid_nodes(allnodes,valid_tris):
    valid_nodes = []
    for node in allnodes:
        valid = False
        for tri in valid_tris:
            if node in tri.vertices:
                valid = True
        if valid:
            valid_nodes.append(node)
    return valid_nodes

def find_next_wall_node(current_node,prev_node,wallnodes,walltriangles,first,check_clockwise=True):

    # Collect triangles that share current_node
    adjacent_wall_triangles = []
    for tri in walltriangles:
        if current_node in tri.vertices:
            adjacent_wall_triangles.append(tri)

    n_adjacent_triangles = len(adjacent_wall_triangles)

#    print("current_node = %d"%current_node.id)
#    print("n_adjacent_trianges = %d"%n_adjacent_triangles)

    next_node = -1
    # Loop through the adjacent wall triangles that share the current node
    for tri in adjacent_wall_triangles:
#        print(tri.id)
        # Create list of adjacent triangles that excludes the one under consideration
        other_adjacent_triangles = copy.deepcopy(adjacent_wall_triangles)
        other_adjacent_triangles.remove(tri)

#        print("len(other_adjacent_trianges = %d"%len(other_adjacent_triangles))
#        print(other_adjacent_triangles[0].vertices[0].id)
#        print(other_adjacent_triangles[0].vertices[1].id)
#        print(other_adjacent_triangles[0].vertices[2].id)
        
#        other_adjacent_triangle_vertices = []
#        other_adjacent_triangle_vertices = []
#        for other_triangle in other_adjacent_triangles:
#            other_adjacent_triangle_vertices.append(other_triangle.vertices[0])
#            other_adjacent_triangle_vertices.append(other_triangle.vertices[1])
#            other_adjacent_triangle_vertices.append(other_triangle.vertices[2])


        # Which vertex of this triangle is the current_node?
        vertex_idx = tri.vertices.index(current_node)

        # Line segments of this triangle that share this vertex
        segments = []
        segments.append( [current_node,tri.vertices[(vertex_idx+1)%3]] )
        segments.append( [current_node,tri.vertices[(vertex_idx+2)%3]] )

        # Loop through segments that share the current node
        for segment in segments:
            # If there are not any other wall triangles that share this segment, we have found a candidate

            segment_shared_with_another_triangle = False
            for othertri in other_adjacent_triangles:
                #print("segment[1] = %d"%segment[1].id)
                #print("othertri.vertices = [%d,%d,%d]"%(othertri.vertices[0].id,othertri.vertices[1].id,othertri.vertices[2].id))
                if segment[1] in othertri.vertices:
                    segment_shared_with_another_triangle = True
                    if not segment[0] in othertri.vertices[:]:
                        sys.exit("Something's very wrong in find_next_wall_node.")
                #print("point %d-%d shared with another triangle %d"%(segment[0].id,segment[1].id,int(segment_shared_with_another_triangle)))
            #print("point %d in wallnodes? %d"%(segment[1].id,int(segment[1] in wallnodes)))
            #print("not shared_with_another_triangle? %d"%(not segment_shared_with_another_triangle))
            #TODO: fix clockwise check logic
            if (segment[1] in wallnodes) and (not segment_shared_with_another_triangle):
                if first:
                    # Ensure we start by going counterclockwise from the low field side
                    if (segment[1].coords[1] < current_node.coords[1]) or not check_clockwise:
                        next_node=segment[1]
                elif (segment[1] != prev_node):
                    if (next_node != -1) and check_clockwise:
                        sys.exit("Found multiple candidates for next_node. Logic of code fails.")
                    next_node = segment[1]



    if next_node == -1:
        sys.exit("Could not find a candidate next_node.")

    return next_node

# WallVertex is a special case of Vertex, where the vertex ID is an array
# that specifies the Surface ID and vertex ID within that surface. 
class WallVertex(Vertex):
    def __init__(self,wallid,vertexid,R,Z):
        self.id = [wallid,vertexid]
        super().__init__(self.id,R,Z)




