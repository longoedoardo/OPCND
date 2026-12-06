function XYZW = cub_cube_mpx3D(deg)
%CUB_CUBE_MPX3D Cubatura di Chebyshev non tensoriale su [-1,1]^3.
%   XYZW = CUB_CUBE_MPX3D(deg) restituisce una regola esatta per i
%   polinomi di grado totale <= deg. I pesi si riferiscono alla misura
%   di Chebyshev non normalizzata, la stessa di cub_gausscheb_tens3D:
%       dmu = dx dy dz / sqrt((1-x^2)(1-y^2)(1-z^2)).
%   Pertanto la somma dei pesi e' pi^3.
%
%   La regola usa due sottogriglie complementari di nodi di
%   Chebyshev-Lobatto. Quando n e' pari sceglie una famiglia mista,
%   che impiega meno nodi della famiglia EEE/OOO.
%
%   Riferimento: S. De Marchi, M. Vianello, Y. Xu,
%   BIT Numerical Mathematics 49 (2009), 55-73.
%   DOI: 10.1007/s10543-009-0210-7.

validateattributes(deg, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'integer', 'nonnegative'}, mfilename, 'deg');

n = floor(deg / 2) + 1;
c = cos((0:n) * pi / n);
E = c(1:2:end);
O = c(2:2:end);

if mod(n, 2) == 0
    [X1, Y1, Z1] = ndgrid(E, E, O);
    [X2, Y2, Z2] = ndgrid(O, O, E);
else
    [X1, Y1, Z1] = ndgrid(E, E, E);
    [X2, Y2, Z2] = ndgrid(O, O, O);
end

XYZ = [X1(:), Y1(:), Z1(:); X2(:), Y2(:), Z2(:)];
num_endpoints = sum(abs(XYZ) == 1, 2);
W = (4 * pi^3 / n^3) * 2.^(-num_endpoints);
XYZW = [XYZ, W];
end
