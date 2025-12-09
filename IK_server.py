#!/usr/bin/env python

# Copyright (C) 2017 Electric Movement Inc.
#
# This file is part of Robotic Arm: Pick and Place project for Udacity
# Robotics nano-degree program
#
# All Rights Reserved.

# Author: Harsh Pandya

# import modules
import rospy
import tf
from kuka_arm.srv import *
from trajectory_msgs.msg import JointTrajectory, JointTrajectoryPoint
from geometry_msgs.msg import Pose
from mpmath import *
from sympy import *


def handle_calculate_IK(req):
    rospy.loginfo("Received %s eef-poses from the plan" % len(req.poses))
    if len(req.poses) < 1:
        print "No valid poses received"
        return -1

    # Your FK code here
    # Create symbols
    q1, q2, q3, q4, q5, q6, q7 = symbols('q1:8')  # theta_i
    d1, d2, d3, d4, d5, d6, d7 = symbols('d1:8')
    a0, a1, a2, a3, a4, a5, a6 = symbols('a0:7')
    alpha0, alpha1, alpha2, alpha3, alpha4, alpha5, alpha6 = symbols('alpha0:7')
    r, p, y = symbols('r p y')

    # **MODIFIED DH PARAMETERS** untuk KUKA KR210:
    # i | alpha(i-1) | a(i-1) | d(i)  | theta(i)
    # 1 |      0     |   0    | 0.75  |   q1
    # 2 |   -pi/2    |  0.35  |  0    |   q2 - pi/2
    # 3 |      0     |  1.25  |  0    |   q3
    # 4 |   -pi/2    | -0.054 |  1.5  |   q4
    # 5 |    pi/2    |   0    |  0    |   q5
    # 6 |   -pi/2    |   0    |  0    |   q6
    # 7 |      0     |   0    | 0.303 |   q7 = 0
    
    # Create Modified DH parameters
    s = {alpha0:     0,  a0:     0,  d1:  0.75,  q1: q1,
         alpha1: -pi/2,  a1:  0.35,  d2:     0,  q2: q2 - pi/2,  # q2 offset -90°
         alpha2:     0,  a2:  1.25,  d3:     0,  q3: q3,
         alpha3: -pi/2,  a3: -0.054, d4:  1.50,  q4: q4,
         alpha4:  pi/2,  a4:     0,  d5:     0,  q5: q5,
         alpha5: -pi/2,  a5:     0,  d6:     0,  q6: q6,
         alpha6:     0,  a6:     0,  d7: 0.303,  q7: 0}

    # Transformation matrix 
    def TF_Matrix(alpha, a, d, q):
        TF = Matrix([[           cos(q),           -sin(q),           0,             a],
                     [ sin(q)*cos(alpha), cos(q)*cos(alpha), -sin(alpha), -sin(alpha)*d],
                     [ sin(q)*sin(alpha), cos(q)*sin(alpha),  cos(alpha),  cos(alpha)*d],
                     [                0,                 0,           0,              1]])
        return TF

    T0_1 = TF_Matrix(alpha0, a0, d1, q1).subs(s)
    T1_2 = TF_Matrix(alpha1, a1, d2, q2).subs(s)
    T2_3 = TF_Matrix(alpha2, a2, d3, q3).subs(s)
    T3_4 = TF_Matrix(alpha3, a3, d4, q4).subs(s)
    T4_5 = TF_Matrix(alpha4, a4, d5, q5).subs(s)
    T5_6 = TF_Matrix(alpha5, a5, d6, q6).subs(s)
    T6_EE = TF_Matrix(alpha6, a6, d7, q7).subs(s)

    T0_EE = T0_1 * T1_2 * T2_3 * T3_4 * T4_5 * T5_6 * T6_EE

    # RPY (roll, pitch, yaw)
    R_x = Matrix([[1,       0,       0],
                  [0,  cos(r), -sin(r)],
                  [0,  sin(r),  cos(r)]])
    
    R_y = Matrix([[ cos(p), 0,  sin(p)],
                  [      0, 1,       0],
                  [-sin(p), 0,  cos(p)]])
    
    R_z = Matrix([[cos(y), -sin(y), 0],
                  [sin(y),  cos(y), 0],
                  [     0,       0, 1]])

    R_EE = R_z * R_y * R_x
    
    # Correction matrix 
    R_corr = R_z.subs(y, radians(180)) * R_y.subs(p, radians(-90))
    R_EE = R_EE * R_corr

    joint_trajectory_list = []
    
    # Joint limits from URDF (in radians)
    # joint_1: -185 to 185 degrees
    # joint_2: -45 to 85 degrees  
    # joint_3: -210 to 65 degrees
    # joint_4: -350 to 350 degrees
    # joint_5: -125 to 125 degrees
    # joint_6: -350 to 350 degrees
    
    for x in xrange(0, len(req.poses)):
        # IK code starts here
        joint_trajectory_point = JointTrajectoryPoint()

        # Extract end-effector position and orientation 
        px = req.poses[x].position.x
        py = req.poses[x].position.y
        pz = req.poses[x].position.z

        (roll, pitch, yaw) = tf.transformations.euler_from_quaternion(
            [req.poses[x].orientation.x, req.poses[x].orientation.y,
             req.poses[x].orientation.z, req.poses[x].orientation.w])

        Rrpy = R_EE.subs({'r': roll, 'p': pitch, 'y': yaw})

        # Calculate wrist center (WC)
        EE = Matrix([[px], [py], [pz]])
        WC = EE - s[d7] * Rrpy[:, 2]

        # theta1 = atan2(WC_y, WC_x)
        theta1 = atan2(WC[1], WC[0])
        
        # SSS triangle 
        # A: distance from joint 3 to wrist center 
        A = sqrt(s[d4]**2 + s[a3]**2)  # sqrt(1.5^2 + 0.054^2) ≈ 1.50097
        
        # B: distance from joint 2 to wrist center
        # joint 2 berada di (a1, 0, d1) = (0.35, 0, 0.75) dari base
        B = sqrt((sqrt(WC[0]**2 + WC[1]**2) - s[a1])**2 + (WC[2] - s[d1])**2)
        
        # C: a2 = 1.25
        C = s[a2]

        # Law of cosines to get angles
        try:
            # angle_a is opposite to side A (at joint 2)
            angle_a = acos((B**2 + C**2 - A**2) / (2 * B * C))
            # angle_b is opposite to side B (at joint 3)  
            angle_b = acos((A**2 + C**2 - B**2) / (2 * A * C))
        except ValueError as e:
            # If pose is out of reachable workspace
            rospy.logwarn("Pose out of reachable workspace: %s" % str(e))
            continue

        phi = atan2(WC[2] - s[d1], sqrt(WC[0]**2 + WC[1]**2) - s[a1])
        theta2 = pi/2 - angle_a - phi
        
        # gamma = sag angle of link 4 
        gamma = atan2(abs(s[a3]), s[d4])  # atan2(0.054, 1.5) ≈ 0.036
        theta3 = pi/2 - angle_b - gamma

        # Calculate theta4, theta5, theta6 using rotation matrices**
        # Rotation matrix from base to joint 3 
        R0_3 = T0_1[0:3, 0:3] * T1_2[0:3, 0:3] * T2_3[0:3, 0:3]
        R0_3 = R0_3.evalf(subs={q1: theta1, q2: theta2, q3: theta3})  # Note: q2 = theta2 - pi/2
        
        # From joint 3 to end effector (R3_6)
        R3_6 = R0_3.T * Rrpy
        
        # Extract Euler angles from R3_6 (using ZYZ convention)
        theta5 = atan2(sqrt(R3_6[0,2]**2 + R3_6[2,2]**2), R3_6[1,2])
        
        # when sin(theta5) ≈ 0
        if abs(sin(theta5)) < 0.001:  #
            # Gimbal lock
            theta4 = 0
            theta6 = atan2(-R3_6[0,1], R3_6[0,0])
        else:
            if sin(theta5) > 0:
                theta4 = atan2(R3_6[2,2], -R3_6[0,2])
                theta6 = atan2(-R3_6[1,1], R3_6[1,0])
            else:  # sin(theta5) < 0
                theta4 = atan2(-R3_6[2,2], R3_6[0,2])
                theta6 = atan2(R3_6[1,1], -R3_6[1,0])

        # Clip angles to joint limits (from URDF)
        def clip(angle, min_deg, max_deg):
            min_rad = radians(min_deg)
            max_rad = radians(max_deg)
            # Normalize angle to [-pi, pi]
            while angle > pi:
                angle -= 2*pi
            while angle < -pi:
                angle += 2*pi
            return max(min(angle, max_rad), min_rad)
        
        theta1 = clip(theta1, -185, 185)
        theta2 = clip(theta2, -45, 85)
        theta3 = clip(theta3, -210, 65)  # URDF: -210 to (155-90)=65 degrees
        theta4 = clip(theta4, -350, 350)
        theta5 = clip(theta5, -125, 125)
        theta6 = clip(theta6, -350, 350)
        
        joint_2_angle = theta2  
        
        joint_trajectory_point.positions = [theta1,  # joint_1
                                            theta2,  # joint_2 (actual joint angle)
                                            theta3,  # joint_3
                                            theta4,  # joint_4
                                            theta5,  # joint_5
                                            theta6]  # joint_6
        
        joint_trajectory_list.append(joint_trajectory_point)

    rospy.loginfo("length of Joint Trajectory List: %s" % len(joint_trajectory_list))
    return CalculateIKResponse(joint_trajectory_list)


def IK_server():
    # initialize node and declare calculate_ik service
    rospy.init_node('IK_server')
    s = rospy.Service('calculate_ik', CalculateIK, handle_calculate_IK)
    print "Ready to receive an IK request"
    rospy.spin()

if __name__ == "__main__":
    IK_server()