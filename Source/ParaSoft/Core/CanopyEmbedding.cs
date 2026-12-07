using System;

namespace ParaSoft.Core
{
    /// <summary>
    /// Ties every vertex of a part's own canopy model to the simulation lattice, so the
    /// model the player already sees - its texture, its UVs, Custom Parachute Message's
    /// encoded gores, whatever TexturesUnlimited did to it - is what deforms.
    ///
    /// A fabric vertex is located by where it sits on the canopy surface (angle around the
    /// axis, distance down the meridian) and a small offset in that spot's local frame, so
    /// seams, scallops and double-sided fabric keep their shape. A line vertex is located by
    /// how far it is down the suspension lines and which lines it sits between. A riser
    /// vertex - on the shock cord between the part and the confluence - by how far along
    /// that cord it is. Evaluating on the rest lattice reproduces the model exactly;
    /// evaluating on the simulated lattice gives the deformed canopy.
    /// </summary>
    public sealed class CanopyEmbedding
    {
        private const byte DomeRegion = 0;
        private const byte LineRegion = 1;
        private const byte RiserRegion = 2;

        private readonly CanopyLattice lattice;
        private readonly byte[] region;
        private readonly int[] cellA;      // ring (dome) or line segment (lines)
        private readonly int[] gore;
        private readonly float[] fa, fg;
        private readonly Vec3[] offset;    // in (t1, t2, n)
        private readonly Vec3[] normal;    // in (t1, t2, n), may be null
        private readonly Vec3[] tangent;   // in (t1, t2, n), may be null
        private readonly float[] tangentW;
        private float restJunctionLength;

        public int Count { get { return region.Length; } }
        public int DomeCount { get; private set; }
        public int LineCount { get; private set; }
        public int RiserCount { get; private set; }

        /// <summary>
        /// Farthest any line vertex sits from the line it was matched to, at rest. Lines are
        /// thin: anything more than a few centimetres means the lattice's lines are not where
        /// the model's are, and that vertex will be dragged about as they move.
        /// </summary>
        public float MaxLineOffset { get; private set; }
        /// <summary>The same for the riser, which also carries whatever fittings sit near the part.</summary>
        public float MaxRiserOffset { get; private set; }

        private CanopyEmbedding(CanopyLattice lattice, int n, bool normals, bool tangents)
        {
            this.lattice = lattice;
            region = new byte[n];
            cellA = new int[n];
            gore = new int[n];
            fa = new float[n];
            fg = new float[n];
            offset = new Vec3[n];
            if (normals) normal = new Vec3[n];
            if (tangents)
            {
                tangent = new Vec3[n];
                tangentW = new float[n];
            }
        }

        /// <param name="lattice">The lattice the vertices will follow.</param>
        /// <param name="vertices">Vertices in the canopy frame, deployed pose.</param>
        /// <param name="normals">Matching normals, or null.</param>
        /// <param name="tangents">Matching tangents as (x, y, z, w) quadruples, or null.</param>
        public static CanopyEmbedding Compute(CanopyLattice lattice, Vec3[] vertices, Vec3[] normals, float[] tangents)
        {
            var e = new CanopyEmbedding(lattice, vertices.Length, normals != null, tangents != null);
            var s = lattice.Shape;
            var rest = lattice.RestPositions;
            var confH = Vec3.Dot(s.Confluence, s.Axis);
            var hasRiser = s.RiserLength > 1e-3f;
            var junction = s.RiserJunction;
            var hasJunction = hasRiser && junction.Length > 1e-3f;
            e.restJunctionLength = hasJunction ? junction.Length : 0f;

            for (var i = 0; i < vertices.Length; i++)
            {
                var v = vertices[i];
                var h = Vec3.Dot(v, s.Axis);
                var radial = Vec3.Reject(v, s.Axis);
                var rho = radial.Length;
                var theta = MathX.WrapAngle((float)Math.Atan2(Vec3.Dot(v, s.E2), Vec3.Dot(v, s.E1)));
                var gf = theta / MathX.TwoPi * lattice.Gores;
                var g0 = Math.Min((int)gf, lattice.Gores - 1);

                float domeDist;
                var sParam = CanopyFitter.ProjectOntoProfile(s, rho, h, out domeDist);

                // Distance to the nearest line. Which line: the one whose hem point is where
                // the ray from the confluence out through this vertex meets the hem's plane -
                // the confluence need not be on the axis (a cluster's often is not), so the
                // vertex's own angle round the axis is not the line's.
                var hemRho = s.ProfileRho[s.ProfileRho.Length - 1];
                var hemH = s.ProfileH[s.ProfileH.Length - 1];
                var ray = v - s.Confluence;
                var rise = Vec3.Dot(ray, s.Axis);
                var onHem = ray.Length > 0.02f * hemRho && rise > 1e-4f ? s.Confluence + ray * ((hemH - confH) / rise) : v;
                var lineTheta = MathX.WrapAngle((float)Math.Atan2(Vec3.Dot(onHem, s.E2), Vec3.Dot(onHem, s.E1)));
                var lineHem = s.Axis * hemH + (s.E1 * (float)Math.Cos(lineTheta) + s.E2 * (float)Math.Sin(lineTheta)) * hemRho;
                var seg = lineHem - s.Confluence;
                var l2 = seg.SqrLength;
                var t = l2 > 1e-12f ? MathX.Clamp01(Vec3.Dot(ray, seg) / l2) : 0f;
                var lineDist = Vec3.Distance(v, s.Confluence + seg * t);
                var lgf = lineTheta / MathX.TwoPi * lattice.Gores;
                var lg0 = Math.Min((int)lgf, lattice.Gores - 1);

                // Distance to the riser: from the part to the junction a cluster's risers share,
                // if any, then on to this canopy's confluence.
                var riserDist = float.MaxValue;
                var tr = 0f;
                var rseg = 1;
                if (hasRiser)
                {
                    var upper = s.Confluence - junction;
                    tr = MathX.Clamp01(Vec3.Dot(v - junction, upper) / Math.Max(upper.SqrLength, 1e-12f));
                    riserDist = Vec3.Distance(v, junction + upper * tr);
                    if (hasJunction)
                    {
                        var tl = MathX.Clamp01(Vec3.Dot(v, junction) / junction.SqrLength);
                        var dl = Vec3.Distance(v, junction * tl);
                        if (dl < riserDist)
                        {
                            riserDist = dl;
                            tr = tl;
                            rseg = 0;
                        }
                    }
                }

                Vec3 point, t1, t2, nrm;
                var region = LineRegion;
                if (riserDist < lineDist && riserDist < domeDist)
                {
                    e.region[i] = RiserRegion;
                    region = RiserRegion;
                    e.RiserCount++;
                    e.cellA[i] = rseg;
                    e.fa[i] = tr;
                    e.RiserFrame(rest, Vec3.Zero, junction, rseg, tr, s.Axis, out point, out t1, out t2, out nrm);
                }
                else if (domeDist <= lineDist || t > 0.999f)
                {
                    e.region[i] = DomeRegion;
                    e.DomeCount++;
                    var kf = MathX.Clamp(sParam * lattice.Rings, 0f, lattice.Rings);
                    var k0 = Math.Min((int)kf, lattice.Rings - 1);
                    e.cellA[i] = k0;
                    e.fa[i] = kf - k0;
                    e.gore[i] = g0;
                    e.fg[i] = gf - g0;
                    e.DomeFrame(rest, k0, g0, e.fa[i], e.fg[i], s.Axis, out point, out t1, out t2, out nrm);
                    region = DomeRegion;
                }
                else
                {
                    e.region[i] = LineRegion;
                    e.LineCount++;
                    var jf = MathX.Clamp((1f - t) * lattice.LineSegments, 0f, lattice.LineSegments);
                    var j0 = Math.Min((int)jf, lattice.LineSegments - 1);
                    e.cellA[i] = j0;
                    e.fa[i] = jf - j0;
                    e.gore[i] = lg0;
                    e.fg[i] = lgf - lg0;
                    e.LineFrame(rest, j0, lg0, e.fa[i], e.fg[i], s.Axis, out point, out t1, out t2, out nrm);
                }

                var d = v - point;
                e.offset[i] = new Vec3(Vec3.Dot(d, t1), Vec3.Dot(d, t2), Vec3.Dot(d, nrm));
                if (region == LineRegion) e.MaxLineOffset = Math.Max(e.MaxLineOffset, d.Length);
                else if (region == RiserRegion) e.MaxRiserOffset = Math.Max(e.MaxRiserOffset, d.Length);
                if (normals != null)
                {
                    var nn = normals[i];
                    e.normal[i] = new Vec3(Vec3.Dot(nn, t1), Vec3.Dot(nn, t2), Vec3.Dot(nn, nrm));
                }
                if (tangents != null)
                {
                    var tt = new Vec3(tangents[i * 4], tangents[i * 4 + 1], tangents[i * 4 + 2]);
                    e.tangent[i] = new Vec3(Vec3.Dot(tt, t1), Vec3.Dot(tt, t2), Vec3.Dot(tt, nrm));
                    e.tangentW[i] = tangents[i * 4 + 3];
                }
            }
            return e;
        }

        /// <summary>
        /// Positions (and optionally normals and tangents) of every embedded vertex, given
        /// the lattice's particle positions. Output arrays must be Count long (tangents 4x).
        /// The riser, if there is one, runs from the frame origin - the anchor on the part.
        /// </summary>
        public void Evaluate(Vec3[] particles, Vec3[] positions, Vec3[] normalsOut, float[] tangentsOut)
        {
            Evaluate(particles, Vec3.Zero, positions, normalsOut, tangentsOut);
        }

        /// <param name="riserEnd">Where the riser's lower end is: the anchor, or wherever a cut riser trails to.</param>
        public void Evaluate(Vec3[] particles, Vec3 riserEnd, Vec3[] positions, Vec3[] normalsOut, float[] tangentsOut)
        {
            // On its own, a canopy's share of a cluster's riser junction lies on its own riser.
            var toConf = (particles[lattice.ConfluenceIndex] - riserEnd).NormalizedOr(lattice.Shape.Axis);
            Evaluate(particles, riserEnd, riserEnd + toConf * restJunctionLength, positions, normalsOut, tangentsOut);
        }

        /// <param name="riserEnd">Where the riser's lower end is: the anchor, or wherever a cut riser trails to.</param>
        /// <param name="riserJunction">Where a cluster's risers join (see RiserPath); ignored if the model has no junction.</param>
        public void Evaluate(Vec3[] particles, Vec3 riserEnd, Vec3 riserJunction, Vec3[] positions, Vec3[] normalsOut, float[] tangentsOut)
        {
            if (restJunctionLength <= 0f) riserJunction = riserEnd;
            var gores = lattice.Gores;
            var rings = lattice.Rings;
            var lineSegments = lattice.LineSegments;
            var domeCount = lattice.DomeCount;
            var confluenceIndex = lattice.ConfluenceIndex;
            var hemBase = rings * gores;
            var innerLineSegs = lineSegments - 1;

            // A canopy axis for the degenerate cases - fully collapsed rings - taken from the
            // vent towards... the confluence, reversed.
            float vcx = 0f, vcy = 0f, vcz = 0f;
            for (var g = 0; g < gores; g++)
            {
                var vp = particles[g];
                vcx += vp.X; vcy += vp.Y; vcz += vp.Z;
            }
            var invGores = 1f / gores;
            var conf = particles[confluenceIndex];
            var axis = new Vec3(vcx * invGores - conf.X, vcy * invGores - conf.Y, vcz * invGores - conf.Z).NormalizedOr(lattice.Shape.Axis);

            var regArr = region;
            var cellAArr = cellA;
            var goreArr = gore;
            var faArr = fa;
            var fgArr = fg;
            var offArr = offset;
            var nrmArr = normal;
            var tanArr = tangent;
            var tanWArr = tangentW;

            var wantNormals = normalsOut != null && nrmArr != null;
            var wantTangents = tangentsOut != null && tanArr != null;

            // Riser across vector is constant for the whole evaluation.
            var riserAcross = particles[hemBase] - particles[hemBase + (gores >> 1)];

            for (var i = 0; i < regArr.Length; i++)
            {
                float px, py, pz;
                float hx, hy, hz;
                float mx, my, mz;

                var reg = regArr[i];
                if (reg == DomeRegion)
                {
                    var k0 = cellAArr[i];
                    var g0 = goreArr[i];
                    var g1 = g0 + 1;
                    if (g1 == gores) g1 = 0;
                    var fk = faArr[i];
                    var fgv = fgArr[i];

                    var row0 = k0 * gores;
                    var row1 = row0 + gores;
                    var a = particles[row0 + g0];
                    var b = particles[row0 + g1];
                    var c = particles[row1 + g0];
                    var d = particles[row1 + g1];

                    var abx = b.X - a.X; var aby = b.Y - a.Y; var abz = b.Z - a.Z;
                    var cdx = d.X - c.X; var cdy = d.Y - c.Y; var cdz = d.Z - c.Z;

                    var tx = a.X + abx * fgv; var ty = a.Y + aby * fgv; var tz = a.Z + abz * fgv;
                    var bx = c.X + cdx * fgv; var by = c.Y + cdy * fgv; var bz = c.Z + cdz * fgv;

                    mx = bx - tx; my = by - ty; mz = bz - tz;
                    px = tx + mx * fk; py = ty + my * fk; pz = tz + mz * fk;
                    hx = abx + (cdx - abx) * fk; hy = aby + (cdy - aby) * fk; hz = abz + (cdz - abz) * fk;
                }
                else if (reg == LineRegion)
                {
                    var j0 = cellAArr[i];
                    var g0 = goreArr[i];
                    var g1 = g0 + 1;
                    if (g1 == gores) g1 = 0;
                    var fj = faArr[i];
                    var fgv = fgArr[i];

                    var idxA0 = j0 <= 0 ? hemBase + g0 : (j0 >= lineSegments ? confluenceIndex : domeCount + g0 * innerLineSegs + (j0 - 1));
                    var j1 = j0 + 1;
                    var idxA1 = j1 >= lineSegments ? confluenceIndex : domeCount + g0 * innerLineSegs + j0;
                    var idxB0 = j0 <= 0 ? hemBase + g1 : (j0 >= lineSegments ? confluenceIndex : domeCount + g1 * innerLineSegs + (j0 - 1));
                    var idxB1 = j1 >= lineSegments ? confluenceIndex : domeCount + g1 * innerLineSegs + j0;

                    var a0 = particles[idxA0];
                    var a1 = particles[idxA1];
                    var b0 = particles[idxB0];
                    var b1 = particles[idxB1];

                    var daX = a1.X - a0.X; var daY = a1.Y - a0.Y; var daZ = a1.Z - a0.Z;
                    var dbX = b1.X - b0.X; var dbY = b1.Y - b0.Y; var dbZ = b1.Z - b0.Z;

                    var pax = a0.X + daX * fj; var pay = a0.Y + daY * fj; var paz = a0.Z + daZ * fj;
                    var pbx = b0.X + dbX * fj; var pby = b0.Y + dbY * fj; var pbz = b0.Z + dbZ * fj;

                    px = pax + (pbx - pax) * fgv; py = pay + (pby - pay) * fgv; pz = paz + (pbz - paz) * fgv;
                    mx = daX + (dbX - daX) * fgv; my = daY + (dbY - daY) * fgv; mz = daZ + (dbZ - daZ) * fgv;

                    var h0 = particles[hemBase + g0];
                    var h1 = particles[hemBase + g1];
                    hx = h1.X - h0.X; hy = h1.Y - h0.Y; hz = h1.Z - h0.Z;
                }
                else
                {
                    var seg = cellAArr[i];
                    var f = faArr[i];
                    var from = seg == 0 ? riserEnd : riserJunction;
                    var to = seg == 0 ? riserJunction : conf;
                    mx = to.X - from.X; my = to.Y - from.Y; mz = to.Z - from.Z;
                    px = from.X + mx * f; py = from.Y + my * f; pz = from.Z + mz * f;
                    hx = riserAcross.X; hy = riserAcross.Y; hz = riserAcross.Z;
                }

                // Orthonormal frame: m = normalize(meridian), t1 = normalize(hoop - m * dot(hoop, m)),
                // n = cross(t1, m) (already unit length), t2 = m.
                var mLenSq = mx * mx + my * my + mz * mz;
                float t2x, t2y, t2z;
                if (mLenSq > 1e-12f)
                {
                    var invM = 1f / (float)Math.Sqrt(mLenSq);
                    t2x = mx * invM; t2y = my * invM; t2z = mz * invM;
                }
                else
                {
                    t2x = -axis.X; t2y = -axis.Y; t2z = -axis.Z;
                }

                var dotHM = hx * t2x + hy * t2y + hz * t2z;
                var rx = hx - t2x * dotHM;
                var ry = hy - t2y * dotHM;
                var rz = hz - t2z * dotHM;
                var rLenSq = rx * rx + ry * ry + rz * rz;
                float t1x, t1y, t1z, nx, ny, nz;
                if (rLenSq > 1e-12f)
                {
                    var invR = 1f / (float)Math.Sqrt(rLenSq);
                    t1x = rx * invR; t1y = ry * invR; t1z = rz * invR;
                    nx = t1y * t2z - t1z * t2y;
                    ny = t1z * t2x - t1x * t2z;
                    nz = t1x * t2y - t1y * t2x;
                }
                else
                {
                    Vec3 t1v, t2v, nv;
                    MakeFrame(new Vec3(hx, hy, hz), new Vec3(mx, my, mz), axis, new Vec3(px, py, pz), out t1v, out t2v, out nv);
                    t1x = t1v.X; t1y = t1v.Y; t1z = t1v.Z;
                    t2x = t2v.X; t2y = t2v.Y; t2z = t2v.Z;
                    nx = nv.X; ny = nv.Y; nz = nv.Z;
                }

                var o = offArr[i];
                positions[i] = new Vec3(
                    px + t1x * o.X + t2x * o.Y + nx * o.Z,
                    py + t1y * o.X + t2y * o.Y + ny * o.Z,
                    pz + t1z * o.X + t2z * o.Y + nz * o.Z);

                if (wantNormals)
                {
                    var nl = nrmArr[i];
                    normalsOut[i] = new Vec3(
                        t1x * nl.X + t2x * nl.Y + nx * nl.Z,
                        t1y * nl.X + t2y * nl.Y + ny * nl.Z,
                        t1z * nl.X + t2z * nl.Y + nz * nl.Z);
                }
                if (wantTangents)
                {
                    var tl = tanArr[i];
                    var i4 = i << 2;
                    tangentsOut[i4] = t1x * tl.X + t2x * tl.Y + nx * tl.Z;
                    tangentsOut[i4 + 1] = t1y * tl.X + t2y * tl.Y + ny * tl.Z;
                    tangentsOut[i4 + 2] = t1z * tl.X + t2z * tl.Y + nz * tl.Z;
                    tangentsOut[i4 + 3] = tanWArr[i];
                }
            }
        }

        private void DomeFrame(Vec3[] p, int k0, int g0, float fk, float fgv, Vec3 axis,
                               out Vec3 point, out Vec3 t1, out Vec3 t2, out Vec3 n)
        {
            var g1 = g0 + 1;
            var a = p[lattice.Dome(k0, g0)];
            var b = p[lattice.Dome(k0, g1)];
            var c = p[lattice.Dome(k0 + 1, g0)];
            var d = p[lattice.Dome(k0 + 1, g1)];
            var top = Vec3.Lerp(a, b, fgv);
            var bottom = Vec3.Lerp(c, d, fgv);
            point = Vec3.Lerp(top, bottom, fk);
            var hoop = Vec3.Lerp(b - a, d - c, fk);
            var down = bottom - top;
            MakeFrame(hoop, down, axis, point, out t1, out t2, out n);
        }

        private void LineFrame(Vec3[] p, int j0, int g0, float fj, float fgv, Vec3 axis,
                               out Vec3 point, out Vec3 t1, out Vec3 t2, out Vec3 n)
        {
            var g1 = g0 + 1;
            var a0 = p[lattice.LineParticle(g0, j0)];
            var a1 = p[lattice.LineParticle(g0, j0 + 1)];
            var b0 = p[lattice.LineParticle(g1, j0)];
            var b1 = p[lattice.LineParticle(g1, j0 + 1)];
            var pa = Vec3.Lerp(a0, a1, fj);
            var pb = Vec3.Lerp(b0, b1, fj);
            point = Vec3.Lerp(pa, pb, fgv);
            var along = Vec3.Lerp(a1 - a0, b1 - b0, fgv);
            // Near the confluence neighbouring lines meet, so take the hoop direction from
            // the hem instead, where the lines are always apart.
            var hoop = p[lattice.Dome(lattice.Rings, g1)] - p[lattice.Dome(lattice.Rings, g0)];
            MakeFrame(hoop, along, axis, point, out t1, out t2, out n);
        }

        /// <summary>
        /// A point on the riser - segment 0 from its lower end to the junction, segment 1 on
        /// to the confluence - framed so that it turns with the canopy: its first side
        /// direction is taken across the hem.
        /// </summary>
        private void RiserFrame(Vec3[] p, Vec3 end, Vec3 junction, int segment, float f, Vec3 axis,
                                out Vec3 point, out Vec3 t1, out Vec3 t2, out Vec3 n)
        {
            var from = segment == 0 ? end : junction;
            var to = segment == 0 ? junction : p[lattice.ConfluenceIndex];
            var along = to - from;
            point = from + along * f;
            var across = p[lattice.Dome(lattice.Rings, 0)] - p[lattice.Dome(lattice.Rings, lattice.Gores / 2)];
            MakeFrame(across, along, axis, point, out t1, out t2, out n);
        }

        /// <summary>
        /// An orthonormal frame from a hoop direction and a meridian direction, robust to
        /// either collapsing to zero.
        /// </summary>
        private static void MakeFrame(Vec3 hoop, Vec3 meridian, Vec3 axis, Vec3 point,
                                      out Vec3 t1, out Vec3 t2, out Vec3 n)
        {
            var mLen = meridian.Length;
            var m = mLen > 1e-6f ? meridian / mLen : -axis;
            var h = hoop - m * Vec3.Dot(hoop, m);
            var hLen = h.Length;
            if (hLen > 1e-6f) t1 = h / hLen;
            else
            {
                // Hoop collapsed (a streamer): use the direction around the axis instead.
                var radial = Vec3.Reject(point, axis);
                var around = Vec3.Cross(axis, radial);
                around = around - m * Vec3.Dot(around, m);
                t1 = around.NormalizedOr(Vec3.AnyPerpendicular(m));
            }
            // n = hoop x meridian points out of the canopy for the lattice's winding.
            n = Vec3.Cross(t1, m).NormalizedOr(Vec3.AnyPerpendicular(t1));
            t2 = Vec3.Cross(n, t1);
        }
    }
}
