grid on
colormap(jet);

int_max = 10;
%axis([0 int_max 0 int_max 0 int_max]);
axis([-2 2 -2 2 0 8]);
axis equal;
%caxis([qmin-1e15,qmax]);

fprintf('%15s %24.16e\n','qmin',qmin);
fprintf('%15s %24.16e\n','qmax',qmax);

if (Frame == 0)
  camlight;
end;

view(yslice);

shg;
