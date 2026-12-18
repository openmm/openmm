import importlib
import logging
import sys
import unittest
import warnings


class TestSimtkDeprecation(unittest.TestCase):
    """Test deprecation warning when importing simtk.openmm."""

    def _import_simtk_openmm(self):
        if 'simtk.openmm' in sys.modules:
            return importlib.reload(sys.modules['simtk.openmm'])
        import simtk.openmm
        return simtk.openmm

    def test_deprecation_uses_warnings_not_logging(self):
        records = []

        class ListHandler(logging.Handler):
            def emit(self, record):
                records.append(record)

        root_logger = logging.getLogger()
        handler = ListHandler()
        root_logger.addHandler(handler)
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                self._import_simtk_openmm()
        finally:
            root_logger.removeHandler(handler)

        self.assertEqual(records, [])
        self.assertTrue(any(
            issubclass(w.category, UserWarning)
            and "importing 'simtk.openmm' is deprecated" in str(w.message)
            for w in caught
        ))

    def test_deprecation_warning_can_be_filtered(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            warnings.filterwarnings(
                'ignore',
                message="importing 'simtk.openmm' is deprecated.  Import 'openmm' instead.",
            )
            self._import_simtk_openmm()

        self.assertEqual(caught, [])


if __name__ == '__main__':
    unittest.main()
