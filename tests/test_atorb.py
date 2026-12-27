"""
testatorb.py

Copyright (C) 2013 Liam Deacon
MIT License (see LICENSE file for details)

Test Atorb - checks whether the Atorb class functions as expected
"""

import os
import sys
import unittest


def print_test_message(text):
    sys.stderr.write(str(text) + "...")
    sys.stderr.flush()


class Test(unittest.TestCase):
    def test_atorb(self):
        """Test Atorb class instance"""
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        at = Atorb()
        self.assertTrue(isinstance(at, Atorb))

    def test_info(self):
        """Test static method Atorb.get_quantum_info"""
        sys.stderr.write("\n")
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        self.assertEqual(Atorb.get_quantum_info("3d6"), (3, 2, [1.5, 2.5], [2.4, 3.6]))

    def test_core_replace(self):
        """Test static method Atorb.replace_core_config"""
        sys.stderr.write("\n")
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        self.assertTrue(Atorb.replace_core_config("[Ar]"), "1s2 2s2 2p6 3s2 3p6")

    def test_radon_core(self):
        """Test that each orbital of the [Rn] core has its own entry"""
        sys.stderr.write("\n")
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        self.assertEqual(
            Atorb.replace_core_config("[Rn] 7s1").split(),
            "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 5s2 4d10 5p6 4f14 5d10 6s2 6p6 7s1".split(),
        )

    def test_calc(self):
        """Test static method Atorb.gen_input"""
        sys.stderr.write("\n")
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        import tempfile

        file = Atorb.gen_input("C", rel=True, output=tempfile.NamedTemporaryFile().name)
        self.assertTrue(os.path.isfile(file))

    def test_calculate_returns_to_start_folder(self):
        """Test static method Atorb.calculate_Q_density returns to the folder it started in"""
        sys.stderr.write("\n")
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        import tempfile

        start_dir = os.getcwd()
        output_dir = tempfile.mkdtemp()
        input_file = Atorb.gen_input("C", filename=os.path.join(output_dir, "atorb_C.txt"), output="at_C.i")
        try:
            result = Atorb.calculate_Q_density(
                input=input_file, output_dir=output_dir, subroutine=lambda filename: None
            )
            self.assertEqual(os.getcwd(), start_dir)
        finally:
            os.chdir(start_dir)
        self.assertEqual(result, os.path.join(output_dir, "at_C.i"))

    def test_calculate_returns_to_start_folder_after_an_error(self):
        """Test static method Atorb.calculate_Q_density returns to the folder it started in after an error"""
        sys.stderr.write("\n")
        print_test_message(self.shortDescription())
        from phaseshifts.atorb import Atorb

        import tempfile

        def failing_subroutine(filename):
            raise RuntimeError("no result")

        start_dir = os.getcwd()
        output_dir = tempfile.mkdtemp()
        input_file = Atorb.gen_input("C", filename=os.path.join(output_dir, "atorb_C.txt"), output="at_C.i")
        try:
            with self.assertRaises(RuntimeError):
                Atorb.calculate_Q_density(input=input_file, output_dir=output_dir, subroutine=failing_subroutine)
            self.assertEqual(os.getcwd(), start_dir)
        finally:
            os.chdir(start_dir)


if __name__ == "__main__":
    # import sys;sys.argv = ['', 'Test.testName']
    sys.stderr.write("======================================================================\n")
    sys.stderr.write("TESTING: %s\n" % os.path.basename(__file__))
    sys.stderr.write("======================================================================\n")
    unittest.main()
