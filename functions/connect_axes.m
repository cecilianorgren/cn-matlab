function h = connect_axes(ax1, p1, ax2, p2, varargin)
% Draw a line from data point p1=[x y] in ax1 to p2=[x y] in ax2.
n1 = d2n(ax1, p1);  n2 = d2n(ax2, p2);
h = annotation(ancestor(ax1,'figure'), 'line', [n1(1) n2(1)], [n1(2) n2(2)], varargin{:});
end