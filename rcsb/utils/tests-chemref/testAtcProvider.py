##
# File:    AtcProviderTests.py
# Author:  J. Westbrook
# Date:    1-Nov-2018
# Version: 0.001
#
# Update:
#  30-Nov-2026 dwp  Add an offline test for classes with no parent in the source data
#
##
"""
Various utilities for extracting data from the ATC hierarchy.

"""

__docformat__ = "google en"
__author__ = "John Westbrook"
__email__ = "jwest@rcsb.rutgers.edu"
__license__ = "Apache 2.0"

import logging
import os
import unittest

from rcsb.utils.chemref.AtcProvider import AtcProvider

HERE = os.path.abspath(os.path.dirname(__file__))
TOPDIR = os.path.dirname(os.path.dirname(HERE))

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger()


class AtcProviderTests(unittest.TestCase):
    def setUp(self):
        self.__cachePath = os.path.join(HERE, "test-output")

    def tearDown(self):
        pass

    def testReadAtcInfo(self):
        atcP = AtcProvider(cachePath=self.__cachePath, useCache=False)
        version = atcP.getVersion()
        self.assertTrue(version is not None)
        tnL = atcP.getTreeNodeList()
        logger.info("length of tree list %d", len(tnL))
        self.assertGreaterEqual(len(tnL), 6000)
        idLin = atcP.getIdLineage("B05DB")
        logger.info("ID Lineage %r", idLin)
        atcName = atcP.getAtcName("B05DB")
        logger.info("ATC Name %r", atcName)
        nameLin = atcP.getNameLineage("B05DB")
        logger.info("Name Lineage %r", nameLin)
        # for tn in tnL:
        #    logger.info(">>>node %r", tn)

    def testMissingParents(self):
        """Classes with an empty "Parents" value get the parent inferred from the ATC code (offline, no download)."""
        ns = "http://purl.bioontology.org/ontology/ATC/"
        rowL = [
            ("L", "http://www.w3.org/2002/07/owl#Thing", "Antineoplastic and immunomodulating agents", "1"),
            ("L01", ns + "L", "Antineoplastic agents", "2"),
            ("L01E", ns + "L01", "Protein kinase inhibitors", "3"),
            ("L01EX", ns + "L01E", "Other protein kinase inhibitors", "4"),
            ("L01EX01", ns + "L01EX", "sunitinib", "5"),
            ("L01EX17", "", "capmatinib", ""),
            ("Z99ZZ99", "", "no known parent", ""),
        ]
        atcL = [{"Class ID": ns + cId, "Parents": pId, "Preferred Label": name, "Synonyms": "", "Definitions": "", "ATC LEVEL": level} for cId, pId, name, level in rowL]
        atcP = AtcProvider(cachePath=os.path.join(self.__cachePath, "atc-missing-parents"), useCache=True)
        with self.assertLogs("rcsb.utils.chemref.AtcProvider", level="WARNING") as logCm:
            pD = atcP._AtcProvider__extractHierarchy(atcL)  # pylint: disable=protected-access
        self.assertEqual(len(logCm.records), 2)
        self.assertEqual(pD["L"], None)
        self.assertEqual(pD["L01EX01"], "L01EX")
        self.assertEqual(pD["L01EX17"], "L01EX")
        self.assertEqual(pD["Z99ZZ99"], None)
        #
        atcP._AtcProvider__atcD = {"names": atcP._AtcProvider__extractNames(atcL), "parents": pD}  # pylint: disable=protected-access
        self.assertEqual(atcP.getIdLineage("L01EX17"), ["L", "L01", "L01E", "L01EX", "L01EX17"])
        self.assertEqual(atcP.getNameLineage("L01EX17")[-1], "capmatinib")
        tnL = atcP.getTreeNodeList()
        self.assertEqual(len(tnL), len(rowL))
        self.assertTrue(all(tn["id"] for tn in tnL))
        tnD = {tn["id"]: tn for tn in tnL}
        self.assertEqual(tnD["L01EX17"]["parents"], ["L01EX"])
        self.assertEqual(tnD["L01EX17"]["depth"], 4)
        #
        # A cache built before this fix holds '' for these parents: the lineage stops there instead of failing
        atcP._AtcProvider__atcD["parents"]["L01EX17"] = ""  # pylint: disable=protected-access
        self.assertEqual(atcP.getIdLineage("L01EX17"), ["L01EX17"])
        self.assertEqual(atcP.getIdLineage("NOT_A_CODE"), ["NOT_A_CODE"])


def readAtcInfo():
    suiteSelect = unittest.TestSuite()
    suiteSelect.addTest(AtcProviderTests("testReadAtcInfo"))
    suiteSelect.addTest(AtcProviderTests("testMissingParents"))
    return suiteSelect


if __name__ == "__main__":

    mySuite = readAtcInfo()
    unittest.TextTestRunner(verbosity=2).run(mySuite)
