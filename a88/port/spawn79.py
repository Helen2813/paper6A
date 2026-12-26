"""Use a separate importable module so spawn can pickle its initializer."""
from transport79 import launch

if __name__ == '__main__':
    launch()
