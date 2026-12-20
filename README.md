# CUBIST (Controlled Underactuated Balancing and Inertial Stabilization Testbed)
Building a self-balancing cube as a personal project to learn about control theory and state estimation.

### Controller Design
I've started by learning about control theory from Steven Brunton's [Control Bootcamp]([https://e](https://www.youtube.com/playlist?list=PLMrJAkhIeNNR20Mz-VpzgfQs5zrYi085m)) and designing a controller in MatLab for a simplified 1-D system.\
\
v1 - Continuous LQR controller and nonlinear simulation assuming the full state is known.\
v2 - Continuous LQR controller and nonlinear simulation with theta estimated using a complimentary filter (with a typical sensor uncertainity).\
v3 - Discrete LQR controller and nonlinear simulation.\
\
