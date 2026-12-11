clear; clc; close all;

x = [10 11 12 13 14 15 16];% lockdown resource
y = [0.155 0.1483 0.141 0.135 0.130 0.124 0.1189];% healthcare capacity

plot(x, y, '-o', 'LineWidth', 1.5, 'MarkerSize', 6);

xlabel('x');
ylabel('y');
title('x vs y');
grid on;