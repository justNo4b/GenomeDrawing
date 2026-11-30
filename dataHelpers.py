from decimal import Decimal

def _workloadFromText(text):
        return text.split(" ")

def _getBoolFromInt(i):
        if (i == 1):
            return True
        return False

def _paramToDouble(text):
        return Decimal(text)

def _paramToint(text):
        return int(text)

def _paramToFileFormat(text):
        if (text == "snapgene"):
                return text
        return "gb"


def _getDictFromTheInput(colors, aliases):
        result = {}
        id = -1
        for c in colors:
                id += 1
                value = c.get()
                if (value != ""):
                        s = aliases[id].get('1.0', 'end-1c').strip(" ").strip("\n")
                        keys = s.split(",")
                        for k in keys:
                                if (k not in result and k != ""): result[k] = value

        return result