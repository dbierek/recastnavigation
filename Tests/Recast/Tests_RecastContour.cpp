#include <math.h>
#include <vector>

#include "catch2/catch_amalgamated.hpp"

#include "Recast.h"
#include "RecastAlloc.h"

namespace
{
// A walkable surface made of a lower floor (y = 0, x = [0, 2]), a ramp (x = [2, 4]) and an upper floor
// (y = rampHeight, x = [4, 6]), spanning z = [zMin, zMax].
const float rampHeight = 0.8f;

void addQuad(std::vector<float>& verts, std::vector<int>& tris,
			 const float x0, const float y0, const float x1, const float y1, const float zMin, const float zMax)
{
	const int base = static_cast<int>(verts.size()) / 3;
	const float quad[] = {
		x0, y0, zMin,
		x0, y0, zMax,
		x1, y1, zMax,
		x1, y1, zMin,
	};
	verts.insert(verts.end(), quad, quad + 12);
	const int quadTris[] = { base, base + 1, base + 2, base, base + 2, base + 3 };
	tris.insert(tris.end(), quadTris, quadTris + 6);
}

struct RampScene
{
	rcContext context;
	rcCompactHeightfield chf;
	float cs = 0.1f;
	float ch = 0.05f;

	// The heightfield covers z = [zMin - borderSize * cs, zMax + borderSize * cs] when the geometry
	// extends past it, which makes the z-edges of the walkable area tile border edges.
	RampScene(const float geomZMin, const float geomZMax, const float hfZMin, const float hfZMax, const int borderSize)
	{
		std::vector<float> verts;
		std::vector<int> tris;
		addQuad(verts, tris, 0.0f, 0.0f, 2.0f, 0.0f, geomZMin, geomZMax);
		addQuad(verts, tris, 2.0f, 0.0f, 4.0f, rampHeight, geomZMin, geomZMax);
		addQuad(verts, tris, 4.0f, rampHeight, 6.0f, rampHeight, geomZMin, geomZMax);

		const float bmin[] = { -0.5f, -0.5f, hfZMin };
		const float bmax[] = { 6.5f, 1.5f, hfZMax };
		int width = 0;
		int height = 0;
		rcCalcGridSize(bmin, bmax, cs, &width, &height);

		const int walkableHeight = 10;
		const int walkableClimb = 4;
		rcHeightfield* solid = rcAllocHeightfield();
		REQUIRE(rcCreateHeightfield(&context, *solid, width, height, bmin, bmax, cs, ch));
		const int ntris = static_cast<int>(tris.size()) / 3;
		std::vector<unsigned char> areas(ntris, 0);
		rcMarkWalkableTriangles(&context, 45.0f, verts.data(), static_cast<int>(verts.size()) / 3, tris.data(), ntris, areas.data());
		REQUIRE(rcRasterizeTriangles(&context, verts.data(), static_cast<int>(verts.size()) / 3, tris.data(), areas.data(), ntris, *solid, walkableClimb));
		REQUIRE(rcBuildCompactHeightfield(&context, walkableHeight, walkableClimb, *solid, chf));
		rcFreeHeightField(solid);
		REQUIRE(rcBuildDistanceField(&context, chf));
		REQUIRE(rcBuildRegions(&context, chf, borderSize, 0, 0));
	}
};

// Returns the largest vertical distance between a raw contour vertex and the simplified contour.
float maxContourHeightError(const rcContourSet& cset)
{
	float maxError = 0.0f;
	for (int c = 0; c < cset.nconts; ++c)
	{
		const rcContour& cont = cset.conts[c];
		// Find the raw vertex of each simplified vertex.
		std::vector<int> rawIndices;
		for (int i = 0; i < cont.nverts; ++i)
		{
			const int* v = &cont.verts[i * 4];
			int found = -1;
			for (int j = 0; j < cont.nrverts && found == -1; ++j)
			{
				const int* rv = &cont.rverts[j * 4];
				if (rv[0] == v[0] && rv[1] == v[1] && rv[2] == v[2])
					found = j;
			}
			REQUIRE(found != -1);
			rawIndices.push_back(found);
		}
		for (int i = 0; i < cont.nverts; ++i)
		{
			const int* a = &cont.verts[i * 4];
			const int* b = &cont.verts[((i + 1) % cont.nverts) * 4];
			const float abx = static_cast<float>(b[0] - a[0]);
			const float abz = static_cast<float>(b[2] - a[2]);
			const float len = abx * abx + abz * abz;
			for (int j = rawIndices[i]; j != rawIndices[(i + 1) % cont.nverts]; j = (j + 1) % cont.nrverts)
			{
				const int* rv = &cont.rverts[j * 4];
				float t = len > 0 ? (abx * (rv[0] - a[0]) + abz * (rv[2] - a[2])) / len : 0.0f;
				t = rcClamp(t, 0.0f, 1.0f);
				const float y = a[1] + t * (b[1] - a[1]);
				maxError = rcMax(maxError, fabsf(y - rv[1]) * cset.ch);
			}
		}
	}
	return maxError;
}

// Returns true if the poly mesh has a vertex close to the given world position.
bool hasPolyMeshVertex(const rcPolyMesh& mesh, const float x, const float y, const float z)
{
	for (int i = 0; i < mesh.nverts; ++i)
	{
		const unsigned short* v = &mesh.verts[i * 3];
		const float vx = mesh.bmin[0] + v[0] * mesh.cs;
		const float vy = mesh.bmin[1] + v[1] * mesh.ch;
		const float vz = mesh.bmin[2] + v[2] * mesh.cs;
		if (fabsf(vx - x) <= 0.15f && fabsf(vy - y) <= 0.15f && fabsf(vz - z) <= 0.15f)
			return true;
	}
	return false;
}

// Returns the largest height of a polygon's vertex above or below the plane fitted to the polygon's vertices.
float maxPolyPlaneError(const rcPolyMesh& mesh, const int polyIndex)
{
	const unsigned short* poly = &mesh.polys[polyIndex * mesh.nvp * 2];
	int count = 0;
	while (count < mesh.nvp && poly[count] != RC_MESH_NULL_IDX)
		++count;
	float normal[3] = { 0.0f, 0.0f, 0.0f };
	float centroid[3] = { 0.0f, 0.0f, 0.0f };
	for (int i = 0; i < count; ++i)
	{
		const unsigned short* a = &mesh.verts[poly[i] * 3];
		const unsigned short* b = &mesh.verts[poly[(i + 1) % count] * 3];
		const float ax = a[0] * mesh.cs, ay = a[1] * mesh.ch, az = a[2] * mesh.cs;
		const float bx = b[0] * mesh.cs, by = b[1] * mesh.ch, bz = b[2] * mesh.cs;
		normal[0] += (ay - by) * (az + bz);
		normal[1] += (az - bz) * (ax + bx);
		normal[2] += (ax - bx) * (ay + by);
		centroid[0] += ax / count;
		centroid[1] += ay / count;
		centroid[2] += az / count;
	}
	float maxError = 0.0f;
	for (int i = 0; i < count; ++i)
	{
		const unsigned short* v = &mesh.verts[poly[i] * 3];
		const float d = normal[0] * (v[0] * mesh.cs - centroid[0]) + normal[1] * (v[1] * mesh.ch - centroid[1]) +
			normal[2] * (v[2] * mesh.cs - centroid[2]);
		maxError = rcMax(maxError, fabsf(d / normal[1]));
	}
	return maxError;
}

int polyVertexCount(const rcPolyMesh& mesh, const int polyIndex)
{
	const unsigned short* poly = &mesh.polys[polyIndex * mesh.nvp * 2];
	int count = 0;
	while (count < mesh.nvp && poly[count] != RC_MESH_NULL_IDX)
		++count;
	return count;
}
}

TEST_CASE("rcBuildContours height tessellation", "[recast, contours]")
{
	const float maxError = 1.3f;
	const float maxHeightError = maxError * 0.1f;

	SECTION("Without the flag, edges are simplified across changes of slope")
	{
		RampScene scene(0.0f, 2.0f, -0.5f, 2.5f, 0);
		rcContourSet cset;
		REQUIRE(rcBuildContours(&scene.context, scene.chf, maxError, 0, cset, RC_CONTOUR_TESS_WALL_EDGES));
		REQUIRE(cset.nconts > 0);
		REQUIRE(maxContourHeightError(cset) > maxHeightError + cset.ch);
	}

	SECTION("With the flag, simplified edges follow the height of the raw contour")
	{
		RampScene scene(0.0f, 2.0f, -0.5f, 2.5f, 0);
		rcContourSet cset;
		REQUIRE(rcBuildContours(&scene.context, scene.chf, maxError, 0, cset, RC_CONTOUR_TESS_WALL_EDGES | RC_CONTOUR_TESS_HEIGHT_ERROR));
		REQUIRE(cset.nconts > 0);
		REQUIRE(maxContourHeightError(cset) <= maxHeightError);
	}

	SECTION("With the flag, the poly mesh keeps the vertices at the change of slope on tile borders")
	{
		// The geometry extends past the tile in z, so the z-edges of the walkable area are tile border edges.
		const int borderSize = 3;
		RampScene scene(-1.0f, 3.0f, -0.3f, 2.3f, borderSize);
		const float borderZMin = 0.0f;
		const float borderZMax = 2.0f;

		rcContourSet withoutFlag;
		REQUIRE(rcBuildContours(&scene.context, scene.chf, maxError, 0, withoutFlag, RC_CONTOUR_TESS_WALL_EDGES));
		rcPolyMesh meshWithoutFlag;
		REQUIRE(rcBuildPolyMesh(&scene.context, withoutFlag, 6, meshWithoutFlag));
		REQUIRE(!hasPolyMeshVertex(meshWithoutFlag, 2.0f, 0.0f, borderZMin));
		REQUIRE(!hasPolyMeshVertex(meshWithoutFlag, 4.0f, rampHeight, borderZMin));

		rcContourSet withFlag;
		REQUIRE(rcBuildContours(&scene.context, scene.chf, maxError, 0, withFlag, RC_CONTOUR_TESS_WALL_EDGES | RC_CONTOUR_TESS_HEIGHT_ERROR));
		rcPolyMesh meshWithFlag;
		REQUIRE(rcBuildPolyMesh(&scene.context, withFlag, 6, meshWithFlag));
		REQUIRE(hasPolyMeshVertex(meshWithFlag, 2.0f, 0.0f, borderZMin));
		REQUIRE(hasPolyMeshVertex(meshWithFlag, 4.0f, rampHeight, borderZMin));
		REQUIRE(hasPolyMeshVertex(meshWithFlag, 2.0f, 0.0f, borderZMax));
		REQUIRE(hasPolyMeshVertex(meshWithFlag, 4.0f, rampHeight, borderZMax));
	}
}

namespace
{
// Adds a square contour of 20 x 20 cells at x = [x0, x0 + 20], z = [0, 20], with the given corner heights in cells.
void addSquareContour(rcContourSet& cset, const int index, const int x0, const int heights[4])
{
	rcContour& cont = cset.conts[index];
	cont.nverts = 4;
	cont.verts = (int*)rcAlloc(sizeof(int) * 4 * 4, RC_ALLOC_PERM);
	cont.nrverts = 0;
	cont.rverts = NULL;
	cont.reg = (unsigned short)(index + 1);
	cont.area = RC_WALKABLE_AREA;
	const int corners[4][2] = { { x0, 0 }, { x0, 20 }, { x0 + 20, 20 }, { x0 + 20, 0 } };
	for (int i = 0; i < 4; ++i)
	{
		cont.verts[i * 4 + 0] = corners[i][0];
		cont.verts[i * 4 + 1] = heights[i];
		cont.verts[i * 4 + 2] = corners[i][1];
		cont.verts[i * 4 + 3] = 0;
	}
}

// Four squares side by side: flat, with one corner raised 0.5 m, tilted along x but exactly planar, and with one
// corner raised by a single cell height (0.1 m).
void buildSquares(rcContourSet& cset)
{
	cset.cs = 0.1f;
	cset.ch = 0.1f;
	cset.width = 110;
	cset.height = 20;
	cset.borderSize = 0;
	cset.maxError = 1.3f;
	const float bmin[3] = { 0.0f, 0.0f, 0.0f };
	const float bmax[3] = { 11.0f, 1.0f, 2.0f };
	rcVcopy(cset.bmin, bmin);
	rcVcopy(cset.bmax, bmax);
	cset.nconts = 4;
	cset.conts = (rcContour*)rcAlloc(sizeof(rcContour) * 4, RC_ALLOC_PERM);
	const int flat[4] = { 0, 0, 0, 0 };
	const int bent[4] = { 0, 0, 5, 0 };
	const int tilted[4] = { 0, 0, 5, 5 };
	const int slightlyBent[4] = { 0, 0, 1, 0 };
	addSquareContour(cset, 0, 0, flat);
	addSquareContour(cset, 1, 30, bent);
	addSquareContour(cset, 2, 60, tilted);
	addSquareContour(cset, 3, 90, slightlyBent);
}

int countPolysWithVerts(const rcPolyMesh& mesh, const int count)
{
	int result = 0;
	for (int i = 0; i < mesh.npolys; ++i)
		result += polyVertexCount(mesh, i) == count ? 1 : 0;
	return result;
}
}

TEST_CASE("rcBuildPolyMesh plane error limit", "[polymesh]")
{
	rcContext context;
	rcContourSet cset;
	buildSquares(cset);

	SECTION("Without a limit, every square is merged into one polygon, bent or not")
	{
		rcPolyMesh mesh;
		REQUIRE(rcBuildPolyMesh(&context, cset, 6, mesh));
		REQUIRE(mesh.npolys == 4);
		float worst = 0.0f;
		for (int i = 0; i < mesh.npolys; ++i)
			worst = rcMax(worst, maxPolyPlaneError(mesh, i));
		REQUIRE(worst > 0.1f);
	}

	SECTION("A negative limit builds the same mesh as no limit")
	{
		rcPolyMesh unlimited;
		REQUIRE(rcBuildPolyMesh(&context, cset, 6, unlimited));
		rcPolyMesh negative;
		REQUIRE(rcBuildPolyMesh(&context, cset, 6, -1.0f, negative));
		REQUIRE(negative.npolys == unlimited.npolys);
		REQUIRE(negative.nverts == unlimited.nverts);
		for (int i = 0; i < unlimited.npolys * unlimited.nvp * 2; ++i)
			REQUIRE(negative.polys[i] == unlimited.polys[i]);
	}

	SECTION("With a limit, the bent square stays two triangles and the others are merged")
	{
		const float maxPlaneError = 0.05f;
		rcPolyMesh mesh;
		REQUIRE(rcBuildPolyMesh(&context, cset, 6, maxPlaneError, mesh));
		REQUIRE(mesh.npolys == 5);
		REQUIRE(countPolysWithVerts(mesh, 4) == 3);
		for (int i = 0; i < mesh.npolys; ++i)
			REQUIRE(maxPolyPlaneError(mesh, i) <= maxPlaneError);
	}

	SECTION("With a limit of zero, only exactly planar squares are merged")
	{
		rcPolyMesh mesh;
		REQUIRE(rcBuildPolyMesh(&context, cset, 6, 0.0f, mesh));
		REQUIRE(mesh.npolys == 6);
		REQUIRE(countPolysWithVerts(mesh, 4) == 2);
		for (int i = 0; i < mesh.npolys; ++i)
			REQUIRE(maxPolyPlaneError(mesh, i) <= 1e-5f);
	}
}
