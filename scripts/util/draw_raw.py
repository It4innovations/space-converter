#####################################################################################################################
# Copyright(C) 2023-2026 IT4Innovations National Supercomputing Center, VSB - Technical University of Ostrava
#
# This program is free software : you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
#####################################################################################################################

# Developer helper: view slices of a dense RAW volume written by space_converter
# (--dense-file 1, little-endian float32, x fastest), and a few kernel experiments.
#
# Usage: python draw_raw.py <file.raw> NX [NY NZ] [--slice Z]

import sys

import numpy as np
import matplotlib.pyplot as plt

def read_vdb(filename, dim):
    import pyopenvdb as vdb

    grid = vdb.read(filename, gridname='density')
    array = np.ndarray((dim, dim, dim), np.float32)
    grid.copyToArray(array, ijk=(0, 0, 0))

    array = np.transpose(array, axes=(2, 1, 0))  # New shape: (z, y, x)

    return array

def read_raw(filename, dim, dim_y=None, dim_z=None):
    """Read a RAW float32 volume; returns an array of shape (z, y, x)."""
    nx = dim
    ny = dim if dim_y is None else dim_y
    nz = dim if dim_z is None else dim_z
    array = np.fromfile(filename, dtype="<f4")
    array = array.reshape((nz, ny, nx))  # x is the fastest axis

    return array

def print_info2(array1, array2):
    print(array1.shape, array2.shape)
    print(np.sqrt(np.sum((array1 - array2) ** 2)))

    # Compute absolute differences
    #differences = np.abs(array1 - array2).flatten()
    # top_n = 1000
    # largest_differences = np.sort(differences)[-top_n:][::-1]
    # print(largest_differences)

    print("array1", np.min(array1), np.max(array1))
    print("array2", np.min(array2), np.max(array2))

def print_info1(array1):
    print(array1.shape)
    print("array1", np.min(array1), np.max(array1))

def draw_slice_ramp(array1, s):
    #vmin = np.min(array1) / 10000
    #vmax = np.max(array1) / 10000
    
    # array1 has shape (z, y, x): take the slice z = s
    slice_50 = array1[s, :, :]

    # Plot the slice using a color ramp
    plt.figure(figsize=(10, 10))
    plt.imshow(slice_50, cmap='viridis') #, vmin=vmin, vmax=vmax)  # You can use other colormaps like 'plasma', 'inferno', etc.
    plt.colorbar(label="Intensity")  # Add a colorbar to show the intensity scale
    plt.title(f"Slice z={s} with Color Ramp")
    plt.xlabel("X-axis")
    plt.ylabel("Y-axis")
    plt.show()

def draw_radius(array1, max_radius):
    # Extract the slice at index 50 along the first axis
    slice_50 = array1[50, :, :]

    # Create a figure
    fig, ax = plt.subplots(figsize=(10, 10))

    # Iterate through the 2D slice and plot circles for non-zero values
    for y in range(slice_50.shape[0]):  # Iterate over rows
        for x in range(slice_50.shape[1]):  # Iterate over columns
            value = slice_50[y, x]
            if value > 0:  # Draw a circle only for non-zero values
                circle = plt.Circle((x, y), radius=value/max_radius, color='blue', alpha=0.5)
                ax.add_artist(circle)

    # Set limits to fit the grid
    ax.set_xlim(0, slice_50.shape[1])
    ax.set_ylim(0, slice_50.shape[0])
    ax.set_aspect('equal')  # Keep the aspect ratio square

    # Invert the y-axis to match the matrix layout
    ax.invert_yaxis()

    # Add labels and title
    plt.title("Circles Representing Non-Zero Values (Radius = Value)")
    plt.xlabel("X-axis")
    plt.ylabel("Y-axis")

    plt.show()

def voxelization2D():
    # Define parameters
    radius = 1.0  # Radius of the sphere
    origin_value = 1.0  # Original value of the sphere
    grid_size = 9  # Number of pixels along one dimension (3x3 grid)
    sigma = 0.5  # Standard deviation for the Gaussian kernel

    # Create a grid of coordinates
    x = np.linspace(-1.5 * radius, 1.5 * radius, grid_size)
    y = np.linspace(-1.5 * radius, 1.5 * radius, grid_size)
    xx, yy = np.meshgrid(x, y)

    # Calculate distances from the center (0, 0)
    distances = np.sqrt(xx**2 + yy**2)

    # Apply Gaussian kernel
    gaussian_kernel = np.exp(-distances**2 / (2 * sigma**2))

    # Normalize the kernel so the sum matches the original sphere value
    voxel_values = gaussian_kernel / np.sum(gaussian_kernel) * origin_value

    # Display the voxelized grid
    plt.imshow(voxel_values, cmap='hot', interpolation='nearest', origin='lower')
    plt.colorbar(label='Pixel Value')
    plt.title('Voxelized 2D Sphere with Gaussian Kernel')
    plt.xticks(range(grid_size), labels=np.round(x, 2))
    plt.yticks(range(grid_size), labels=np.round(y, 2))
    plt.xlabel('X Coordinate')
    plt.ylabel('Y Coordinate')
    plt.show()

    # Print the voxel values and their sum
    #print("Voxel values:\n", voxel_values)
    print("Sum of voxel values:", np.sum(voxel_values))

def gaussian_kernel_3d(size: int, sigma: float):
    """
    Generate a 3D Gaussian kernel.
    
    Parameters:
    - size: int, the size of the kernel along one dimension (must be odd).
    - sigma: float, the standard deviation of the Gaussian distribution.
    
    Returns:
    - kernel: 3D numpy array of shape (size, size, size).
    """
    ax = np.linspace(-(size // 2), size // 2, size)
    x, y, z = np.meshgrid(ax, ax, ax, indexing='ij')
    kernel = np.exp(-(x**2 + y**2 + z**2) / (2 * sigma**2))
    kernel /= np.sum(kernel)
    return kernel

def gauss3d():
    # Create a 3D Gaussian kernel with size 3x3x3 and sigma 1
    kernel_size = 9
    sigma = 1.0
    gaussian_kernel = gaussian_kernel_3d(kernel_size, sigma)

    # Verify that the sum of all elements equals 1
    sum_of_elements = np.sum(gaussian_kernel)

    print("3D Gaussian Kernel:")
    #print(gaussian_kernel)
    print("\nSum of all elements in the kernel:", sum_of_elements)

    # Check if the sum is approximately 1
    if np.isclose(sum_of_elements, 1.0):
        print("\nThe sum of all elements in the Gaussian kernel is approximately 1.")
    else:
        print("\nThe sum of all elements in the Gaussian kernel is not approximately 1.")

def test_gaus3d():
    import numpy as np
    import math

    # Parameters
    px, py, pz = 4.0, 4.0, 4.0
    iradiusx, iradiusy, iradiusz = 2, 2, 2

    # Initialize the kernels array and sum
    kernels_size = (iradiusx + 1) * (iradiusy + 1) * (iradiusz + 1) * 8
    kernels = np.zeros(kernels_size)
    kernels_sum = 0.0

    # Populate the kernels array
    for sx in range(int(px - iradiusx), int(px + iradiusx) + 1):
        for sy in range(int(py - iradiusy), int(py + iradiusy) + 1):
            for sz in range(int(pz - iradiusz), int(pz + iradiusz) + 1):
                dx = sx - px
                dy = sy - py
                dz = sz - pz

                sigma = 1.0
                W = math.exp(-1.0 * (dx**2 + dy**2 + dz**2) / (2 * sigma**2))  # Gaussian kernel

                density = W
                norm = W

                index = (
                    iradiusx * iradiusy * (sz - pz + iradiusz) +
                    iradiusx * (sy - py + iradiusy) +
                    (sx - px + iradiusx)
                )
                kernels[int(index)] = density
                kernels_sum += norm

    # Check the sum
    density_check = 0.0
    for sx in range(int(px - iradiusx), int(px + iradiusx) + 1):
        for sy in range(int(py - iradiusy), int(py + iradiusy) + 1):
            for sz in range(int(pz - iradiusz), int(pz + iradiusz) + 1):
                index = (
                    iradiusx * iradiusy * (sz - pz + iradiusz) +
                    iradiusx * (sy - py + iradiusy) +
                    (sx - px + iradiusx)
                )
                W = kernels[int(index)]
                density_check += W / kernels_sum

    # Verify the result
    if abs(density_check - 1.0) > 1e-5:
        print(f"Error: check sum is not one: {density_check}")
    else:
        print("Density check passed. Sum is approximately 1.0")

def test2():
    import numpy as np
    import math

    # Parameters
    px, py, pz = 4.0, 4.0, 4.0
    iradiusx, iradiusy, iradiusz = 2, 2, 2

    # Determine the size of the kernel based on the radius
    kernel_dim_x = 2 * iradiusx + 1
    kernel_dim_y = 2 * iradiusy + 1
    kernel_dim_z = 2 * iradiusz + 1

    # Initialize the kernels array
    kernels = np.zeros((kernel_dim_x, kernel_dim_y, kernel_dim_z))
    kernels_sum = 0.0

    # Populate the kernels array
    for sx in range(kernel_dim_x):
        for sy in range(kernel_dim_y):
            for sz in range(kernel_dim_z):
                dx = sx - iradiusx
                dy = sy - iradiusy
                dz = sz - iradiusz

                sigma = 1.0
                W = math.exp(-1.0 * (dx**2 + dy**2 + dz**2) / (2 * sigma**2))  # Gaussian kernel

                kernels[sx, sy, sz] = W
                kernels_sum += W

    # Normalize the kernel
    kernels /= kernels_sum

    # Check the sum
    density_check = np.sum(kernels)

    # Verify the result
    if abs(density_check - 1.0) > 1e-5:
        print(f"Error: check sum is not one: {density_check}")
    else:
        print("Density check passed. Sum is approximately 1.0")

def test3():
    import numpy as np
    import math

    # Parameters
    px, py, pz = 4.0, 4.0, 4.0  # Center position
    iradiusx, iradiusy, iradiusz = 2, 2, 2  # Radii

    # Kernel dimensions
    kernel_dim_x = 2 * iradiusx + 1
    kernel_dim_y = 2 * iradiusy + 1
    kernel_dim_z = 2 * iradiusz + 1

    # Initialize the kernel and sum
    kernels = np.zeros((kernel_dim_x, kernel_dim_y, kernel_dim_z))
    kernels_sum = 0.0

    # Populate the kernel array
    for sx in range(kernel_dim_x):
        for sy in range(kernel_dim_y):
            for sz in range(kernel_dim_z):
                dx = sx - iradiusx
                dy = sy - iradiusy
                dz = sz - iradiusz

                sigma = 1.0
                # Gaussian kernel formula
                W = math.exp(-1.0 * (dx**2 + dy**2 + dz**2) / (2 * sigma**2))

                kernels[sx, sy, sz] = W
                kernels_sum += W

    # Normalize the kernel so the sum equals 1
    kernels /= kernels_sum

    # Verify the normalization
    density_check = np.sum(kernels)

    # Print results
    if abs(density_check - 1.0) > 1e-6:
        print(f"Error: check sum is not one: {density_check}")
    else:
        print("Density check passed. Sum is approximately 1.0")

    # Optional: Print the kernel values
    #print("3D Gaussian Kernel:")
    #print(kernels)


def main(argv):
    import argparse
    parser = argparse.ArgumentParser(description="Show a z-slice of a space_converter RAW volume")
    parser.add_argument("raw", help="RAW file (float32, x fastest)")
    parser.add_argument("dims", type=int, nargs="+", help="NX, or NX NY NZ")
    parser.add_argument("--slice", type=int, default=None, help="z index (default: middle)")
    args = parser.parse_args(argv)
    if len(args.dims) not in (1, 3):
        parser.error("give NX or NX NY NZ")
    nx, ny, nz = (args.dims * 3) if len(args.dims) == 1 else args.dims
    array1 = read_raw(args.raw, nx, ny, nz)
    print_info1(array1)
    draw_slice_ramp(array1, nz // 2 if args.slice is None else args.slice)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
