
from=1
subplot(2, 2, 1);
semilogy (DATA(from:end,2));
xlabel ('Residual');
ylabel ('iteration');

subplot(2, 2, 2);
semilogy (DATA(from:end,3));
hold on
semilogy (DATA(from:end,4));
hold off
xlabel ('Cost');
ylabel ('iteration');

subplot(2, 2, 3);
semilogy (DATA(from:end,1));
xlabel ('Sparse elements')
%xlabel ('Correction ww');
ylabel ('iteration');

% subplot(2, 2, 4);
% semilogy (DATA(from:end,6));
% xlabel ('Newton F');
% ylabel ('iteration');