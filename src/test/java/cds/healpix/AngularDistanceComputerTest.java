// Copyright 2017-2018 - Universite de Strasbourg/CNRS
// The CDS HEALPix library is developped by the Centre de Donnees
// astronomiques de Strasbourgs (CDS) from the following external papers:
//  - [Gorsky2005]     - "HEALPix: A Framework for High-Resolution Discretization and
//                       Fast Analysis of Data Distributed on the Sphere"
//                       http://adsabs.harvard.edu/abs/2005ApJ...622..759G
//  - [Calabretta2004] - "Mapping on the HEALPix grid"
//                       http://adsabs.harvard.edu/abs/2004astro.ph.12607C
//  - [Calabretta2007] - "Mapping on the HEALPix grid"
//                       http://adsabs.harvard.edu/abs/2007MNRAS.381..865C
//  - [Reinecke2015]   - "Efficient data structures for masks on 2D grids"
//                       http://adsabs.harvard.edu/abs/2015A&A...580A.132R
// It is distributed under the terms of the BSD License 2.0
//
// This file is part of the CDS HEALPix library.
//

package cds.healpix;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

public class AngularDistanceComputerTest {

  private static final double[] ANGLE_SCALES = new double[] {
    1e-6,   // <= 1e-5 branch (threshold 1e-4)
    1e-4,   // <= 1e-3 branch (threshold 1e-2)
    5e-3,   // <= 1e-2 branch (threshold 0.5e-1)
    1e-1    // > 1e-2 branch (exact Math)
  };

  private static double vincentyDistInRad(final double lonARad, final double latARad,
      final double lonBRad, final double latBRad) {
    final double dLon = lonBRad - lonARad;
    final double cosLatA = Math.cos(latARad);
    final double sinLatA = Math.sin(latARad);
    final double cosLatB = Math.cos(latBRad);
    final double sinLatB = Math.sin(latBRad);
    final double cosDLon = Math.cos(dLon);
    final double sinDLon = Math.sin(dLon);
    final double x = cosLatB * sinDLon;
    final double y = cosLatA * sinLatB - sinLatA * cosLatB * cosDLon;
    final double num = Math.sqrt(x * x + y * y);
    final double den = sinLatA * sinLatB + cosLatA * cosLatB * cosDLon;
    return Math.atan2(num, den);
  }

  @Test
  public void testTrigSmallAndLargeSignedAngles() {
    final double[] angles = new double[] {
      0.0, 1e-6, 1e-3, 0.02, 0.1, 1.0, Math.PI - 1e-5, Math.PI
    };
    final double[] asinVals = new double[] {
      0.0, 1e-6, 1e-3, 0.02, 0.1, 0.5, 0.9
    };
    for (final double scale : ANGLE_SCALES) {
      final AngularDistanceComputer adc = AngularDistanceComputer.getComputer(scale);
      for (final double a : angles) {
        assertEquals(Math.cos(a), adc.cos(a), 1e-13);
        assertEquals(Math.cos(-a), adc.cos(-a), 1e-13);
        assertEquals(Math.sin(a), adc.sin(a), 1e-13);
        assertEquals(Math.sin(-a), adc.sin(-a), 1e-13);
      }
      for (final double v : asinVals) {
        assertEquals(Math.asin(v), adc.asin(v), 1e-12);
        assertEquals(Math.asin(-v), adc.asin(-v), 1e-12);
      }
    }
  }

  @Test
  public void testHaversineAcrossZeroMeridianAndNegativeDiffs() {
    // Pairs straddling RA = 0 (yielding deltaLon ~ +/-2*PI) and general pairs
    // at equatorial, mid-latitude and polar declinations.
    final double[][] pairsDeg = new double[][] {
      { 359.9999,   0.0,     0.0001,   0.0     },
      {   0.0001,   0.0,   359.9999,   0.0     },
      { 359.9999, -70.0,     0.0005, -70.0001  },
      {   0.0005, -70.0001, 359.9999, -70.0    },
      { 359.99,    89.5,     0.01,    89.4999  },
      {   0.01,    89.4999, 359.99,   89.5     },
      { 180.0,     10.0,    90.0,    -20.0     },
      {  90.0,    -20.0,   180.0,     10.0     }
    };
    for (final double scale : ANGLE_SCALES) {
      final AngularDistanceComputer adc = AngularDistanceComputer.getComputer(scale);
      for (final double[] pair : pairsDeg) {
        final double lonA = Math.toRadians(pair[0]);
        final double latA = Math.toRadians(pair[1]);
        final double lonB = Math.toRadians(pair[2]);
        final double latB = Math.toRadians(pair[3]);
        final double expected = vincentyDistInRad(lonA, latA, lonB, latB);
        final double actual = adc.haversineDistInRad(
            lonB - lonA, latB - latA, Math.cos(latA), Math.cos(latB));
        assertEquals(expected, actual, 1e-12);
      }
    }
  }

  @Test
  public void testApproxConeAcrossZeroMeridian() {
    // 1 arcsec cone centered just below RA = 360 deg must include a cell
    // just above RA = 0 deg that holds a point within the cone radius.
    final double radiusRad = Math.toRadians(1.0 / 3600.0);
    final double[][] casesDeg = new double[][] {
      { 359.99998565956395,   0.34040737631350687, 0.00010245119917826387,   0.34016666666666673 },
      { 359.99997225809693, -69.9605,              0.0007094078628370805,  -69.9604899929997     }
    };
    final int depth = 16;
    final HealpixNested hn = Healpix.getNested(depth);
    final HealpixNestedFixedRadiusConeComputer cc = hn.newConeComputerApprox(radiusRad);
    for (final double[] c : casesDeg) {
      final double coneLon = Math.toRadians(c[0]);
      final double coneLat = Math.toRadians(c[1]);
      final double ptLon = Math.toRadians(c[2]);
      final double ptLat = Math.toRadians(c[3]);
      assertTrue(vincentyDistInRad(coneLon, coneLat, ptLon, ptLat) < radiusRad);
      final long ptHash = hn.hash(ptLon, ptLat);
      final HealpixNestedBMOC bmoc = cc.overlappingCells(coneLon, coneLat);
      boolean found = false;
      final FlatHashIterator it = bmoc.flatHashIterator();
      while (it.hasNext()) {
        if (it.next() == ptHash) {
          found = true;
          break;
        }
      }
      assertTrue("Cone across RA=0 missed cell " + ptHash, found);
    }
  }

}
