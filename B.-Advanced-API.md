If you need finer control and/or customization you can directly use the low-level modules:

- [`hex_coordinates`](https://github.com/bellomia/HoneyTools/blob/master/src/hex_coordinates.f90)
- [`hex_geometries`](https://github.com/bellomia/HoneyTools/blob/master/src/hex_geometries.f90)
- [`hex_layout`](https://github.com/bellomia/HoneyTools/blob/master/src/hex_layout.f90)
- [`hex_neighbors`](https://github.com/bellomia/HoneyTools/blob/master/src/hex_neighbors.f90)
- [`xy_coordinates`](https://github.com/bellomia/HoneyTools/blob/master/src/xy_coordinates.f90)
- [`xy_neighbors`](https://github.com/bellomia/HoneyTools/blob/master/src/xy_neighbors.f90)

To do that it is strongly advised to look carefully at the full [API documentation](https://bellomia.github.io/honeytools/). As a demonstration of the flexibility of the package we report here one notable example. 

## How to build hexagonal flakes with _random vacancies_?

```fortran
program random_vacancies

   use hex_coordinates
   use hex_layout
   use hex_geometries
   use xy_coordinates
   use xy_neighbors
   use honeyplots, only: plot
```
We import `honeyplots` too, so to have access to the visualization facilities, but that's not necessary to build the lattice and the neighbor-shells/masks.

Let's start declaring a lattice object, a unit-cell, and a _orientation_ object. Finally two logical masks and two 2D-real arrays, to define our custom unit-vectors and collect the nearest/next-nearest neighbors information.
```fortran
   implicit none

   type(xy_lattice)        :: lattice
   type(unit_cell)         :: mycell
   logical,allocatable     :: NN(:,:),NNN(:,:)
   real(8)                 :: e1(2),e2(2)
   type(hex_orientation)   :: mybasis
```
So let's define our custom unit-cell as:
```fortran
   ! Custom lattice unit vectors
   e1 = 3d0/2d0*[1d0, 1d0/sqrt(3d0)]
   e2 = 3d0/2d0*[1d0,-1d0/sqrt(3d0)]

   ! Define the hex_orientation object
   mybasis = hex_orientation(uq=e1,ur=e2,angle=1d0)

   ! Init the unit-cell with a custom lattice spacing
   mycell = unit_cell(mybasis,size=10,origin=[0,0])
```
And call a hand-crafted builder for our "holed" flake!
```fortran
   ! Call the special custom builder: get_holed_flake
   lattice = get_holed_flake(10,mycell)
   call xy_next_nearest_neighbors(lattice,NNN,NN)
   call plot(lattice,NN,figure_name='holed1.svg')
   call plot(lattice,NN,NNN,figure_name='holed2.svg')

contains

   impure function get_holed_flake(radius,layout) result(flake)
      !! Build a hexagon-shaped honeycomb flake, with random vacancies!
      integer,intent(in)            :: radius
      type(unit_cell),intent(in)    :: layout
      type(xy_lattice)              :: flake
      type(hex),allocatable         :: hexagons(:)
      integer                       :: i,j,k
      real(8)                       :: u
      do i = -radius,+radius
         do j = max(-radius,-i-radius),min(radius,-i+radius)
            k = randi(i,j)
            if(mod(k,2)/=0)then
               call hex_insert(hexagons,hex(i,j))
            endif
         enddo
      enddo
      flake = hex2lattice(mycell,hexagons)
   end function

   !> Generate random integer in {p,p+1,…,q}
   impure integer function randi(p,q)
      integer,intent(in)   :: p,q
      real(8)              :: r
      call random_number(r)
      randi = p + floor((q+1-p)*r)
   end function

end program random_vacancies
```
This would output:

|Realization  | #1  | #2  | #3 |
|-------------|-----|-----|----|
|NN-bonds only|![holed1_custom](https://user-images.githubusercontent.com/56808633/191355924-741bb39b-71dd-49e6-904a-54e8ebb9ea1f.svg)|     ![holed1_another](https://user-images.githubusercontent.com/56808633/191356053-deadabe0-91a6-43a0-a51d-b30b40d4f0e2.svg)|![holed1](https://user-images.githubusercontent.com/56808633/191357387-bfea3626-1f08-469f-b2b8-8cd78f04474f.svg)|
|NN+NNN links |![holed2_custom](https://user-images.githubusercontent.com/56808633/191355977-38d2d448-c7be-4136-a4e7-33f68a7eca31.svg)|![holed2_another](https://user-images.githubusercontent.com/56808633/191356110-696a0e32-01db-44be-95e2-b854465e2986.svg)|![holed2](https://user-images.githubusercontent.com/56808633/191357503-bb5e4e89-1a52-42de-9bfd-5ff4f784d055.svg)|

You can run the entire program (and so get other realizations) with the `fpm test "advanced_api"` command, from any folder of your git clone (the fortran package manager is git aware).

---------

Note that the custom unit-cell is not necessary to the main focus of the program, you could just request 
```fortran
mycell = unit_cell(armchair,size=10)
``` 
and get the same qualitative results. So here we show what would be the results for:
```fortran
mycell=unit_cell(zigzag)
```

|Realization  | #1  | #2  |
|-------------|-----|-----|
|NN-bonds only|![holed_zigzag1_NN](https://user-images.githubusercontent.com/56808633/191359097-0dbcbc26-1b2b-4b69-a04a-1515de344a28.svg)|![holed_zigzag2_NN](https://user-images.githubusercontent.com/56808633/191359125-1ac73d35-37c3-495b-87b3-a9bd4a766375.svg)|
|NN+NNN links |![holed_zigzag1_NNN](https://user-images.githubusercontent.com/56808633/191359117-3617ee31-5a9f-42db-839c-fdd64b5bc912.svg)|![holed_zigzag2_NNN](https://user-images.githubusercontent.com/56808633/191359128-f1515c35-42bc-41af-afd1-c57ea160e890.svg)|



