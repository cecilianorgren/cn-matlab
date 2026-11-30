function n = d2n(ax, p)
pos = ax.InnerPosition;                  % plot box in normalized figure units
fx = (p(1)-ax.XLim(1))/diff(ax.XLim);
fy = (p(2)-ax.YLim(1))/diff(ax.YLim);
n  = [pos(1)+fx*pos(3), pos(2)+fy*pos(4)];
end