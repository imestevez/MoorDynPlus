# MoorDynPlus v2.3.12

MoorDynPlus models mooring lines in standalone simulations and in coupled runs with DualSPHysics. The complete integrated source is available in the [DualSPHysics repository](https://github.com/DualSPHysics/DualSPHysics/). DualSPHysics packages and examples can be found on the [downloads page](https://dual.sphysics.org/downloads/), and the documentation is available in the [DualSPHysics wiki](https://dualsphysics.github.io/docs/).

## Build

From the repository root, configure and build the coupled library with CMake:

```sh
cmake -S src/source/Source_DSphMoorDynPlus -B build/coupled
cmake --build build/coupled --config Release
```

The build places the library in `src/lib/linux_gcc` on Linux with GCC or `src/lib/vs2022` on Windows with Visual Studio. On Windows, add `-G "Visual Studio 17 2022" -A x64` to the configure command. For the standalone executable, configure a separate build directory with `-DMOORDYNPLUS_BUILD_EXECUTABLE=ON`.

To build the coupled library directly in Visual Studio 2022, open
[`LibDSphMoorDynPlus_vs2022.sln`](src/VS/LibDSphMoorDynPlus_vs2022.sln) or
[`LibDSphMoorDynPlus.vcxproj`](src/VS/LibDSphMoorDynPlus.vcxproj).
Select `Release | x64` or `Debug | x64` and build. The library is written to
`src/lib/vs2022`.

See the [changelog](src/source/Source_DSphMoorDynPlus/CHANGELOG.md) for the MoorDynPlus version history.

## License

`<MOORDYN>` Copyright (c) 2014-2018 by Matt Hall
`<MOORDYNPLUS>` Copyright (c) 2018-2026 by I. Martinez-Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)
Matt Hall (github.com/mattEhall)

This file is part of MoorDynPlus. MoorDynPlus is free software: you can 
redistribute it and/or modify it under the terms of the GNU General Public 
License as published by the Free Software Foundation, either version 3 of 
the License, or (at your option) any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is
making a combined work based on this library. Thus, the terms and conditions
of the GNU General Public License cover the whole combination. As a special
exception, the copyright holders of MoorDynPlus give you permission to dynamically
link this library with the program DualSPHysics to produce a combined model
featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception
is strictly limited to linking between the compiled MoorDynPlus library and
DualSPHysics. It does not extend to other programs or the use of the MoorDynPlus
source code beyond the stipulations of the GPL. When the exception is used,
this paragraph must be included in the copyright notice.

MoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

You should have received a copy of the GNU General Public License along with
MoorDynPlus. If not, see <http://www.gnu.org/licenses/>.
