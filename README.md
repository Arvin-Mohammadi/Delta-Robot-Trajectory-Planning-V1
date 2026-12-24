# Delta Robot Kinematics

</br>

<table>
<thead>
<tr>
<th align="left" width="1500">Paper</th>
<th align="center" width="650">DOI / Link</th>
</tr>
</thead>
<tbody>
<tr>
<td align="left">Delta Robot Trajectory Planning Experimental Study for Positional Accuracy</td>
<td align="center"><a href="https://doi.org/10.48550/arXiv.2612.33169">10.48550/arXiv.2612.33169</a></td>
</tr>
<tr>
<td align="left">Experimental Study on The Pick-and-Place Operation of a 3-DOF Delta Robot</td>
<td align="center"><a href="https://doi.org/10.1109/ICEE59167.2023.10334699">10.1109/ICEE59167.2023.10334699</a></td>
</tr>
<tr>
<td align="left">Generating a General Culturing Microorganism Pattern Using a Delta Robot</td>
<td align="center"><a href="https://doi.org/10.1109/ICRoM60803.2023.10412424">10.1109/ICRoM60803.2023.10412424</a></td>
</tr>
<tr>
<td align="left">Experimental Study on Automated Pipette Filling Using Delta Robot</td>
<td align="center"><a href="https://doi.org/10.1016/j.slast.2026.100495">10.1016/j.slast.2026.100495</a></td>
</tr>
<tr>
<td align="left">Experimental Study on Autonomous Food Packaging with the Delta Robot</td>
<td align="center"><a href="https://doi.org/10.1109/ICEE63041.2024.10667740">10.1109/ICEE63041.2024.10667740</a></td>
</tr>
</tbody>
</table>

</br>

# Inverse and Forward Kinematics

<img align="right" src="https://github.com/user-attachments/assets/c7e1b68f-ebcc-4294-b9e3-4ec0657a5529" style="width: 50%;">

<img align="right" src="https://github.com/user-attachments/assets/ddcef299-3920-42ea-ae3d-cb8c6868c4c0" style="width: 50%;">

When it comes to robot kinematics there are two fundamental questions that you are required to answer. Given a specific location in the real world, what values should my robot's joint be set to in order to get the End-Effector there? This is called Inverse Kinematics. And given the setting of my joints, where is my EE in real world coordinates? This is called Forward Kinematics. The Delta robot is a 3-DOF robot that consists of two parallel platforms. One of them, which we call the EE platform, is capable of moving and the other one, which we call base platform, is not capable of that.

These two platforms are connected with three arms. Each arm has one pin and two universal joints (as shown in the figure) that connect two solid rods. The rod which is connected to base platform by the pin, is called the active rod, and the other one is called the passive rod. The center of the base and EE platforms are marked as $O$ and $O'$ respectively. The pin is denoted as A, the universal joint connecting the passive and active rods, is denoted as B. The universal joint connecting the EE platform and the passive rod is denoted as C.

$$\overrightarrow{(O O')} + \overrightarrow{(O' C_i)} = \overrightarrow{(O A_i)} + \overrightarrow{(A_i B_i)} + \overrightarrow{(B_i C_i)}$$ (Equation 1)

- Inverse Kinematics: so you'll need to solve this equation and find $\theta_{ij}$ with respect to the other variables. this will solve the inverse kinematics problem. $\theta_{1j}$ are the angles of the actuator joints.

- Forward Kinematics: for forward kinematics it, the equation number 1 is solved for $p_x, p_y, p_z$ (position of the EE) with respect to other variables (which is a much easier problem that IK)

<br><br><br>
<br><br><br>
<br><br><br>
<br><br><br>

# Motion Planning with Polynomial Interpolation

this section is dedicated to answer how should you go about writing a code for point to point movement (moving the EE from point 1 to point 2 in 3d space). The first method is called 3-4-5 Polynomial Interpolation. In order to represent each joint motion, a fifth-order polynomial $s(\tau)$ is used here. meaning that, if $\theta_0$ and $\theta_1$ and the corresponding time instants of $t_0$ and $t_1$ are given, the path between them can be interpolated by use of a fifth order polynomial that outputs a predicted $\theta_{pred}(t)$ that $t \ \in \ [t_0, \ t_1]$. the polynomial is shown in the following form:

$$s(\tau) = a\tau^5 + b\tau^4 + c\tau^3 + d\tau^2 + e\tau + f$$

such that

$$0 \leq s \leq 1 \quad 0 \leq \tau \leq 1$$

and

$$\tau = \frac{t}{T}$$

we will thus aim at a normal polynomial that, upon scaling both its argument and the polynomial itself, will allow us to represent each of the joint variables $\theta_j$ throughout its range of motion so that:

$$\theta(t) = \theta_I + (\theta_F - \theta_I)s(\tau)$$

and $\frac{d \theta}{dt}, \ \frac{d^2 \theta}{d t^2}, \ \frac{d^3 \theta}{d t^3}$ are calculated by defferentiating the above formula
with the boundary conditions at: 

$$s(0), \ s^\prime (0), \ s^{\prime \prime} (0), \ s(1), \ s^\prime (1), \ s^{\prime \prime} (0)$$

A similar method to 3-4-5 Interpolation is the 4-5-6-7 Polynomial Interpolation which uses a 7th degree polynomial instead. The problem with 3-4-5 polynomial is that the jerk at the boundary can't be set to zero. With the steps similar to the last section and the added boundary conditions of $s^{\prime \prime \prime}(0), \ s^{\prime \prime \prime}(1)$ we solve the system of question generated from the boundary conditions.

<br>

<table>
  <tr>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/b8e48e85-def9-428e-98ba-4a5acd2ec76f" alt="345" width="100%">
      <br>
      <sub>3-4-5 Polynomial Interpolation</sub>
    </td>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/f9114033-1acd-459f-8fee-c2fcca246abd" alt="4567" width="100%">
      <br>
      <sub>4-5-6-7 Polynomial Interpolation</sub>
    </td>
  </tr>
</table>

<br>

# Motion Planning with Trapezoidal Method

In Trapezoidal method we have 3 phases, constant positive acceleration, constant velocity, and finally constant negative acceleration:

```math
$$
V(t) =
\begin{cases}
a\,t, & 0 \le t \le T_a \\[4pt]
V_{\max}, & T_a \le t \le T - T_a \\[4pt]
-a\,t, & T - T_a \le t \le T
\end{cases}
$$
```

<br>

<table>
  <tr>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/fffd9945-42f7-4996-9171-2d32577544d6" width="100%">
      <br>
      <sub>Numerical Generation</sub>
    </td>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/ba9e5c63-5652-496e-ac13-35214579f813" width="100%">
      <br>
      <sub>Reference Diagram</sub>
    </td>
  </tr>
</table>

<br>

# Motion Planning with Cubic Spline 

this section is dedicated to planning out a specific trajectory for the robot to go through

## Cubic-spline

one way of interpolating a path of $n+1$ points in space, is by a polynomial of degree $n$. This way might work for 3 or 4 points, but fir higer degree polynomials it can be very computationally expensive. Another way which is much better in terms of computational power needed, is using $n$ polynomials of degree $p$ that $p << n$. The overall function $s(t)$ defined in this manner is called a spline of degree $p$.

### python implementation

- CIRCLE MOVEMENT:
  cubic spline with assigned initial and final velocities --> [trajectory_planing_cubic_spline.py](<https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/trajectory%20planning%20-%20cubic%20splin%20(python)/trajectory_planning_cubic_spline.py>)

Computation of the coefficient for assigned initial and final velocities plot:

![cubic-spline](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/raw_images/cubic-spline.png)

- CIRCLE MOVEMENT:
  cubic spline with assigned initial and final velocities and acceleration --> [trajectory_planing_cubic_spline_4.4.4.py](<https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/trajectory%20planning%20-%20cubic%20splin%20(python)/trajectory_planning_cubic_spline_4.4.4.py>)

Computation of the coefficient for assigned initial and final velocities and acceleration plot:

![cubic-spline-2](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/raw_images/cubic-spline-2.png)

### source

cubic spline (book Trajectory Planning for Automatix Machines and Robots by Luigi Biagiotti and Claudio Melchiorri)

1. cubic spline with assigned initial and final velocities (part 4.4.1)
2. cubic spline with assigned intial and final velocities and acceleration (part 4.4.4)
3. smoothing cubic spline (part 4.4.5)

## Trapezoidal - multi-points

a very common method to obtain trajectoryies with a continuous velocity profile is to use linear motions with parabolic blends, characterized therefore by the typical trapezoidal velocity profiles.

![Trapezoidal through a sequence of points](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/raw_images/Trapezoidal%20through%20a%20sequence%20of%20points.png)

To achieve something like this first we need to initiate a form of velocity prfile and then modify it

### Python Implementation

If the method from point to point trapezoidal movement is used directly for multi-point, velocity becomes zero quite often and in every pre-defined point in the path, which is not acceptable. this kind of behaviour can be seen in the plot below:

![trapezoidal multi-point unmodified](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/raw_images/trapezoidal%20multi-point%20unmodified.png)

[\textbf{Theory and algorithm of modifying the velocity profile above}](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/theory/report.pdf)

after modifying this velocity profile we get the following plots:

![trapezoidal multi-point modified 1](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/raw_images/trapezoidal%20multi-point%20modified%201.png)
![trapezoidal multi-point modified 2](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/raw_images/trapezoidal%20multi-point%20modified%202.png)

## Jacobian

The jacobian matrix relates velocity of EE to the velocity of actuator joints with the relation: $\vec{v} = J \dot{\vec{\theta}}$

### theory

for the IK we have the equations as followed

- $p_x \cos(\Phi_i) - p_y \sin(\Phi_i) = R - r + a \cos(\theta_{1i}) + b \sin(\theta_{3i}) \cos(\theta_{2i} + \theta_{1i})$ (equation 1)
- $p_x \sin(\Phi_i) + p_y \cos(\Phi_i) = b \cos(\theta_{3i})$ (equation 2)
- $p_z = a \sin(\theta_{2i}) + b \sin(\theta_{3i}) \sin(\theta_{2i} + \theta_{1i})$ (equation 3)

from these equation we solve for $\theta_{ij}$ (solution of IK) and solve for $p_x, p_y, p_z$ (solution of FK)

further explanation in the following pdf that i've written according the mentioned references: [jacobian, IK and FK](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/theory/jacobian%20calculations.pdf)

1. [what is Jacobian matrix and how it is calculated](https://www.sciencedirect.com/science/article/pii/S1877050918309876)
2. [how jacobian matrix is used in delta robot trajectory palanning](http://jai.front-sci.com/index.php/jai/article/view/505)
3. [detailed calculation and analysis of Jacobian matrix in delta robot](http://jai.front-sci.com/index.php/jai/article/view/505)

### python implementation

- [jacobian file: IK, FK, jacobian matrix calculation](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/inverse%20and%20forward%20kinematics/IK_method_2.py)

### References

- here's a [good playlist](https://www.youtube.com/playlist?list=PLjx2FAhpTe3FGbcjBbxlhf56qVR0XbVNO) for learning FK and IK

- [Delta Robot Inverse Kinematics](https://sites.google.com/site/deltarobotberkeley/how-it-works)

- [Delta Robot Inverse Kinematics method 1](<https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/theory/Inverse%20Kinematics%20(Delta%20Robot).pdf>)

- [Delta Robot Inverse Kinematics method 2](https://www.researchgate.net/publication/242073945_Delta_robot_Inverse_direct_and_intermediate_Jacobians)

# INVERSE KINEMATICS METHOD 1

![IK](https://i.ibb.co/rGhpdxH/Cam-Scanner-08-18-2022-20-51.jpg)
in the [python code](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/inverse%20and%20forward%20kinematics/IK_method_1.py) i've written `base_radius` and `EE_radius` as the variables but they are not really the radius, they are the triangle sides (shown in the figure above) the method 2 also have this problem

# INVERSE KINEMATICS METHOD 2


### Source

3-4-5 polynomial and 4-5-6-7 polynomial point to point movement, you can learn about this in the book ["Fundamentals of Robotic
Mechanical Systems, theory, methods, and Algorithms, Fourth Edition by Jorge Angeles - chapter 6"](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/theory/Angles_a3hfp_Fundamentals_of_Robotic.pdf)

in [this file](https://github.com/ArthasMenethil-A/Delta_Robot/blob/main/inverse%20and%20forward%20kinematics/IK_method_2.py) `get_theta_ij()` method, returns the IK answer which is angle $\theta$ of the actuator joints

# FORWARD KINEMATICS
