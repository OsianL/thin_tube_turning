%Quick test Data:
ts = 0.01;
t = 0:ts:300*ts;
qs = sin(2*pi*t)';

input.m_points = 300;
input.n_modes = 1;
input.A = 1;
input.lobes = 3;
input.theta = 0;

input.plotting.radius = 10;
input.plotting.gain = 1;
input.plotting.line_width = 2;
input.plotting.color = 'r';

figure(1001);
plot(t,qs);

%filename
fname = "animated_mode_shape.mp4";

%Animate it!
frames = animate_ms(input,qs,1002);

%Write to video file:
v = VideoWriter(fname,"MPEG-4");
open(v)

for i = 1:length(frames)
    frame = frames(i);
    writeVideo(v,frame);
end

close(v)
