import tkinter as tk
import DrawerClass as DC
import dataHelpers as dH
from tkinter import *
from tkinter import ttk
from tkinter import PhotoImage
from PIL import Image, ImageTk



BasicParamValues = {}
Colors = []
ColorAliases = []
CurrentImageFile = "default.png"
MainImageCanvas = tk.Canvas
MainDrawer = DC.MyGenomeDrawer()
CurrentScale = 1
ScaleButtons = []

def CreateColorBox(owner, name, id, startcolor="", startvalue=""):
        
        name_label = ttk.Label(owner, text=name)
        name_label.grid(column=0, row=id, pady=2)       

        name_label = ttk.Label(owner, text="Aliases (,)")
        name_label.grid(column=0, row=id + 1)

        ColorValue = tk.StringVar(value=startcolor)
        entry_box = ttk.Entry(owner, textvariable=ColorValue) 
        entry_box.grid(column=1, row=id, pady=2)
        Colors.append(ColorValue)

        entry_aliases = tk.Text(owner, width= 20, height=2)
        entry_aliases.insert("1.0", startvalue)
        entry_aliases.grid(column=1, row=(id + 1))
        ColorAliases.append(entry_aliases)
        
        return 2

def CreateEditBox(owner, words, id, startvalue=""):
        BasicParamValues[words] = tk.StringVar(value=startvalue)

        name_label = ttk.Label(owner, text=words)
        name_label.grid(column=0, row=id)

        entry_box = ttk.Entry(owner, textvariable=BasicParamValues[words])
        entry_box.grid(column=1, row=id)
        return 1       

def CreateSimpleButton(owner, words, id):
        redraw_button = ttk.Button(owner, text=words, command=lambda: SetMainScale(id))
        redraw_button.grid(column=id, row=0, padx=3, pady= 3)    
        ScaleButtons.append(redraw_button)
        if (id == 3):
                redraw_button.state(['pressed'])  
        return 1


def CreateCheckBox(owner, words, id):
        BasicParamValues[words] = tk.IntVar()
        name_label = ttk.Label(owner, text=words)
        name_label.grid(column=0, row=id)
        checkbutton = ttk.Checkbutton(owner, text=" ", variable=BasicParamValues[words])
        checkbutton.grid(column=1, row=id)
        return 1

def CreateRightFrame():
        id = 1
        frame = ttk.Frame(borderwidth=1, relief=SOLID, width=25)
        frame.pack(ipadx=15, side=LEFT, fill=Y)
        name_label = ttk.Label(frame, text="Basic Settings")
        name_label.grid(column=1, row=0, pady= 3)    
        #### Create top frame  
        id += CreateEditBox(frame, "InputFile: ", id, "Lentimona.gb TBEV.gb")
        id += CreateEditBox(frame, "Width: ", id, "1500")
        id += CreateEditBox(frame, "Height: ", id, "-")
        id += CreateEditBox(frame, "Name: ", id)
        id += CreateEditBox(frame, "FileFormat: ", id, "gb")
        id += CreateCheckBox(frame, "RevCompl: ", id)
        id += CreateEditBox(frame, "DPI: ", id, "300")
        id += CreateCheckBox(frame, "BatchMode: ", id)
        id += CreateEditBox(frame, "Scale: ", id, "1")
        id += CreateCheckBox(frame, "Circular: ", id)
        id += CreateCheckBox(frame, "DrawStop: ", id)
        id += CreateEditBox(frame, "Output: ", id, "default.png")
        redraw_button = ttk.Button(frame, text="Redraw", command=CallReDrawing)
        redraw_button.grid(column=1, row=id, pady= 6)
        name_label = ttk.Label(frame, text="Font settings")
        name_label.grid(column=1, row=id + 1, pady= 3)   
        id += 2
        #Create middle part
        id += CreateEditBox(frame, "ORF_Color_Basic:", id, "Purple")
        id += CreateEditBox(frame, "padding_top:", id, "25")
        id += CreateEditBox(frame, "padding_side:", id, "42")
        id += CreateEditBox(frame, "padding_ORF:", id, "40")
        id += CreateEditBox(frame, "padding_ORF_level:", id, "50")
        id += CreateEditBox(frame, "padding_text:", id, "15")
        id += CreateEditBox(frame, "padding_header_x:", id, "10")
        id += CreateEditBox(frame, "padding_header_y:", id, "37")
        id += CreateEditBox(frame, "circle_point_size:", id, "6")
        id += CreateEditBox(frame, "ORF_width:", id, "13")
        id += CreateEditBox(frame, "line_width:", id, "5")
        id += CreateEditBox(frame, "scale_horizontal:", id, "1")
        id += CreateEditBox(frame, "num_font_size:", id, "13")
        id += CreateEditBox(frame, "head_font_size:", id, "19")
        id += CreateEditBox(frame, "orf_font_size:", id, "16")
        id += CreateEditBox(frame, "title_font_size:", id, "20")
        id += CreateEditBox(frame, "font_file:", id, "OpenSans-Regular.ttf")
        id += CreateEditBox(frame, "font_circular_scale:", id, "2")
        id += CreateEditBox(frame, "font_scale:", id, "1")
        font_button = ttk.Button(frame, text="Apply Settings", command=CallForFontChanges)
        font_button.grid(column=1, row=id, pady= 6)


        name_label = ttk.Label(frame, text="Special Color Settings")
        name_label.grid(column=1, row=id + 1, pady= 3)  
        id += 2
        id += CreateColorBox(frame, "Color 1", id, "Green", "RdRp,polymerase")
        id += CreateColorBox(frame, "Color 2", id, "")  
        font_button = ttk.Button(frame, text="Apply Colors Settings", command=SendColorDictionary)
        font_button.grid(column=1, row=id, pady= 6)

def CreateMainFrame():
        global MainImageCanvas
        frame = ttk.Frame(borderwidth=1, relief=SOLID, width=1500, height=1000)
        #Create canvas with scroll
        canvas = tk.Canvas(frame, width=1500, height=1000)
        v_scrollbar = ttk.Scrollbar(orient="vertical", command=canvas.yview)
        h_scrollbar = ttk.Scrollbar(orient="horizontal", command=canvas.xview)
        MainImageCanvas = canvas
        image = PhotoImage(file="default.png")

        canvas.genome_image = canvas.create_image(0, 0, anchor="nw", image=image)
        canvas.image_ref = image
        canvas.configure(scrollregion=(0, 0, image.width(), image.height()))


        v_scrollbar.pack(side=RIGHT, fill = Y)
        h_scrollbar.pack(side=BOTTOM, fill = X)
        canvas.config(yscrollcommand=v_scrollbar.set)
        canvas.config(xscrollcommand=h_scrollbar.set)
        canvas.pack()
        frame.pack(fill=Y, side=TOP)

def SendColorDictionary():
        colordata = dH._getDictFromTheInput(Colors, ColorAliases)
        MainDrawer.setCustomColorDictionary(colordata)
        return

def CreateBottomFrame():
        frame = ttk.Frame(borderwidth=1, relief=SOLID)
        id = 1
        name_label = ttk.Label(frame, text="Scale Image")
        name_label.grid(column=0, row=0, padx=3, pady= 3)
        id += CreateSimpleButton(frame, "0.25", id)
        id += CreateSimpleButton(frame, "0.5", id)
        id += CreateSimpleButton(frame, "1", id)
        id += CreateSimpleButton(frame, "2", id)
        id += CreateSimpleButton(frame, "4", id)
        frame.pack(side = TOP)

def RefreshImage():
        original_image = Image.open(CurrentImageFile)
        if (CurrentScale == 1):
                resized_image = original_image
        else:
                xsize = int(original_image.width * CurrentScale)
                ysize = int(original_image.height * CurrentScale)
                resized_image = original_image.resize((xsize, ysize))
        new_image = ImageTk.PhotoImage(resized_image)
        MainImageCanvas.itemconfig(MainImageCanvas.genome_image, image=new_image)
        MainImageCanvas.image = new_image
        MainImageCanvas.configure(scrollregion=(0, 0, new_image.width(), new_image.height()))
        return

def CallReDrawing():
        CurrentImageFile = BasicParamValues["Output: "].get()
        MainDrawer.DrawGenomeImage(workload=dH._workloadFromText(BasicParamValues["InputFile: "].get()),
                                   xSize=dH._paramToint(BasicParamValues["Width: "].get()),
                                   xOutput=CurrentImageFile,
                                   dpiUsed=dH._paramToint(BasicParamValues["DPI: "].get()),
                                   rcRNA=dH._getBoolFromInt(BasicParamValues["RevCompl: "].get()),
                                   xName=BasicParamValues["Name: "].get(), 
                                   scale=dH._paramToDouble(BasicParamValues["Scale: "].get()),
                                   circular=dH._getBoolFromInt(BasicParamValues["Circular: "].get()),
                                   drawstops=dH._getBoolFromInt(BasicParamValues["DrawStop: "].get()),
                                   isBatch=dH._getBoolFromInt(BasicParamValues["BatchMode: "].get()),
                                   fileformat=dH._paramToFileFormat(BasicParamValues["FileFormat: "].get()),
                                   height=BasicParamValues["Height: "].get())
        
        RefreshImage()
        return

def CallForFontChanges():
        MainDrawer.setCustomFontData(BasicParamValues)
        return

def SetMainScale(id):
        global CurrentScale

        for item in ScaleButtons:
                item.state(['!pressed'])

        if (id == 1): CurrentScale = 0.25
        elif(id == 2): CurrentScale = 0.5
        elif(id == 3): CurrentScale = 1
        elif(id == 4): CurrentScale = 2
        elif(id == 5): CurrentScale = 4
        else: CurrentScale = 1
        RefreshImage()
        ScaleButtons[id - 1].state(['pressed'])
        return

root = tk.Tk()
style = ttk.Style()
style.theme_use("clam")



root.title("GenomeDrawingUI")
root.geometry("1920x1080")

CreateRightFrame()
CreateMainFrame()
CreateBottomFrame()

mainloop()

